"""Query effective permissions and apply only the experiment's scoped RoleBindings."""

from concurrent.futures import ThreadPoolExecutor
import http.client
import json
import os
from pathlib import Path
import ssl
from threading import Lock, local
from time import monotonic, sleep

from .policy import CONTROL, RELEASES, SIGNERS, SITES, SUBJECTS, deployment, namespace
from .wire import encode


RBAC = "/apis/rbac.authorization.k8s.io/v1"
APPS = "/apis/apps/v1"
REVIEWS = "/apis/authorization.k8s.io/v1/subjectaccessreviews"
GROUPS = ["system:serviceaccounts", f"system:serviceaccounts:{CONTROL}", "system:authenticated"]
VERBS = ("patch", "update")


def binding(site_namespace, name, role, subject):
    return {"apiVersion": "rbac.authorization.k8s.io/v1", "kind": "RoleBinding",
            "metadata": {"namespace": site_namespace, "name": name},
            "roleRef": {"apiGroup": "rbac.authorization.k8s.io", "kind": "Role", "name": role},
            "subjects": [{"kind": "ServiceAccount", "namespace": CONTROL, "name": subject}]}


def release_bindings(start, end, preview):
    for index in range(start, end):
        name = f"release-{index + 1}"
        for site in RELEASES[index]:
            yield binding(namespace(site, preview), name, name, name)


class Kubernetes:
    def __init__(self, workers=16):
        account = Path("/var/run/secrets/kubernetes.io/serviceaccount")
        self.tls = ssl.create_default_context(cafile=account / "ca.crt")
        self.token = (account / "token").read_text().strip()
        self.host = os.environ["KUBERNETES_SERVICE_HOST"]
        self.port = int(os.environ["KUBERNETES_SERVICE_PORT"])
        self.local = local()
        self.pool = ThreadPoolExecutor(max_workers=workers)
        self.retry_lock = Lock()
        self.transport_retries = 0

    def close(self):
        self.pool.shutdown()

    def request(self, method, path, data=None, *, accept=(), retry=False):
        headers = {"Authorization": f"Bearer {self.token}", "Content-Type": "application/json",
                   "Accept": "application/json"}
        body = None if data is None else encode(data)
        attempts = 3 if method in ("GET", "DELETE") or path == REVIEWS or retry else 1
        for attempt in range(attempts):
            conn = getattr(self.local, "client", None)
            if conn is None:
                conn = http.client.HTTPSConnection(self.host, self.port, context=self.tls, timeout=30)
                self.local.client = conn
            try:
                conn.request(method, path, body, headers=headers)
                reply = conn.getresponse()
                result = json.loads(reply.read())
                break
            except (OSError, http.client.HTTPException):
                self.local.client = None
                conn.close()
                if attempt + 1 == attempts:
                    raise
                with self.retry_lock:
                    self.transport_retries += 1
                sleep(0.05 * (attempt + 1))
        if not (200 <= reply.status < 300 or reply.status in accept):
            raise RuntimeError(f"Kubernetes {method} {path}: {reply.status} {result.get('message')}")
        return reply.status, result

    def inventory(self):
        def site_items(pair):
            site, preview = pair
            ns = namespace(site, preview)
            _, listing = self.request("GET", f"{APPS}/namespaces/{ns}/deployments")
            ids = {entry["metadata"]["name"]: int(entry["metadata"]["labels"]["odss-index"])
                   for entry in listing["items"]}
            if ids != {deployment(i): i for i in range(3 * site, 3 * site + 3)}:
                raise ValueError(f"incorrect inventory in {ns}")
            if preview and any(entry["spec"]["replicas"] != 0 for entry in listing["items"]):
                raise ValueError("a preview deployment has running replicas")
            return ids

        return list(self.pool.map(site_items, ((site, preview) for preview in (False, True)
                                              for site in range(SITES))))

    def allows(self, identity, signer, verb, preview):
        request = {"apiVersion": "authorization.k8s.io/v1", "kind": "SubjectAccessReview",
                   "spec": {"user": f"system:serviceaccount:{CONTROL}:{identity}", "groups": GROUPS,
                            "resourceAttributes": {"namespace": namespace(signer // 3, preview),
                                                   "group": "apps", "resource": "deployments",
                                                   "name": deployment(signer), "verb": verb}}}
        _, result = self.request("POST", REVIEWS, request)
        status = result["status"]
        if status.get("evaluationError"):
            raise RuntimeError(f"authorization evaluation failed: {status['evaluationError']}")
        return status["allowed"]

    def snapshot(self, preview):
        queries = [(identity, signer, verb, preview) for identity in SUBJECTS
                   for signer in range(SIGNERS) for verb in VERBS]
        grants = {identity: set() for identity in SUBJECTS}
        allowed = self.pool.map(lambda query: self.allows(*query), queries)
        for (identity, signer, _, _), result in zip(queries, allowed, strict=True):
            if result:
                grants[identity].add(signer)
        return {identity: sorted(signers) for identity, signers in grants.items()}, len(queries)

    def change(self, start, end, preview, *, add):
        def apply(item):
            meta = item["metadata"]
            path = f"{RBAC}/namespaces/{meta['namespace']}/rolebindings"
            if add:
                status, _ = self.request("POST", path, item, accept=(409,), retry=True)
                if status == 409:
                    _, actual = self.request("GET", f"{path}/{meta['name']}")
                    if actual["roleRef"] != item["roleRef"] or actual["subjects"] != item["subjects"]:
                        raise ValueError("existing release binding differs from the requested grant")
            else:
                self.request("DELETE", f"{path}/{meta['name']}", accept=(404,))

        list(self.pool.map(apply, release_bindings(start, end, preview)))

    def wait_bindings(self, start, end, preview, *, granted):
        intended = []
        for index in range(start, end):
            first, last = RELEASES[index]
            intended.extend((f"release-{index + 1}", i, verb, preview) for i in (3 * first, 3 * first + 1, 3 * last + 2)
                            for verb in VERBS)
        checks = 0
        expires = monotonic() + 25
        while True:
            results = list(self.pool.map(lambda query: self.allows(*query), intended))
            checks += len(results)
            if all(result == granted for result in results):
                return checks
            if monotonic() >= expires:
                raise TimeoutError("RoleBinding propagation did not converge")
            sleep(0.15)

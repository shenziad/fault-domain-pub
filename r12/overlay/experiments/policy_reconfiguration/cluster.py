"""Install the declared experiment workloads and identities in the dedicated kind cluster."""

import argparse
import base64
from ipaddress import ip_address
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from .kube import binding
from .policy import CONTROL, RELEASES, SCOPE, SIGNERS, SITES, SUBJECTS, deployment, host, namespace
from .signer import CONTROLLER
from .wire import PORT


RBAC = "rbac.authorization.k8s.io/v1"
ADDRESS_CONFIG = "signer-addresses"
ADDRESS_PATH = "/var/run/odss/signers"
LABEL = {"app.kubernetes.io/part-of": "odss-policy-reconfiguration"}
if SCOPE != "odss":
    LABEL["odss-scope"] = SCOPE


def resource(kind, api, name, namespace_name=None, **body):
    meta = {"name": name, "labels": LABEL}
    if namespace_name:
        meta["namespace"] = namespace_name
    return {"apiVersion": api, "kind": kind, "metadata": meta, **body}


def access_rule(groups, resources, verbs, names=None):
    rule = {"apiGroups": groups, "resources": resources, "verbs": verbs}
    if names:
        rule["resourceNames"] = names
    return rule


def global_resources():
    yield resource("Namespace", "v1", CONTROL)
    for identity in (*SUBJECTS, "runner"):
        yield resource("ServiceAccount", "v1", identity, CONTROL, automountServiceAccountToken=identity == "runner")
    name = f"{SCOPE}-subject-reviewer"
    rule = access_rule(["authorization.k8s.io"], ["subjectaccessreviews"], ["create"])
    yield resource("ClusterRole", RBAC, name, rules=[rule])
    yield resource("ClusterRoleBinding", RBAC, name,
                   roleRef={"apiGroup": "rbac.authorization.k8s.io", "kind": "ClusterRole", "name": name},
                   subjects=[{"kind": "ServiceAccount", "name": "runner", "namespace": CONTROL}])


def scopes(site, ns):
    yield resource("Namespace", "v1", ns)
    rights = {f"ops-{site}": [deployment(3 * site + j) for j in range(3)]}
    role_names = []
    for i, (first, last) in enumerate(RELEASES, 1):
        name = f"release-{i}"
        if site == first:
            rights[name] = ["signer-0", "signer-1"]
        elif site == last:
            rights[name] = ["signer-2"]
        if name in rights:
            role_names.append(name)
    for identity, names in rights.items():
        grant = access_rule(["apps"], ["deployments"], ["update", "patch"], names)
        yield resource("Role", RBAC, identity, ns, rules=[grant])
    identity = f"ops-{site}"
    yield binding(ns, identity, identity, identity)
    rules = [access_rule(["apps"], ["deployments"], ["get", "list"]),
             access_rule(["rbac.authorization.k8s.io"], ["rolebindings"], ["create", "delete", "get", "list"])]
    if role_names:
        rules.append(access_rule(["rbac.authorization.k8s.io"], ["roles"], ["bind"], role_names))
    yield resource("Role", RBAC, "coordinator", ns, rules=rules)
    yield binding(ns, "coordinator", "coordinator", "runner")


def quiet(*args):
    subprocess.run(args, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)


def make_ca(directory):
    quiet("openssl", "req", "-new", "-x509", "-newkey", "ec", "-pkeyopt", "ec_paramgen_curve:P-256",
          "-noenc", "-days", "7", "-subj", "/CN=odss-experiment-ca", "-addext",
          "basicConstraints=critical,CA:TRUE", "-addext", "keyUsage=critical,keyCertSign,cRLSign",
          "-keyout", str(directory / "ca.key"), "-out", str(directory / "ca.crt"))


def identity_secret(directory, cn, name, ns):
    key, cert, csr, extensions = (directory / file for file in ("tls.key", "tls.crt", "tmp.csr", "ext"))
    quiet("openssl", "req", "-new", "-newkey", "ec", "-pkeyopt", "ec_paramgen_curve:P-256", "-noenc",
          "-subj", f"/CN={cn}", "-keyout", str(key), "-out", str(csr))
    extensions.write_text(f"subjectAltName=DNS:{cn}\nbasicConstraints=critical,CA:FALSE\n"
                          "keyUsage=critical,digitalSignature\nextendedKeyUsage=clientAuth,serverAuth\n")
    quiet("openssl", "x509", "-req", "-in", str(csr), "-CA", str(directory / "ca.crt"),
          "-CAkey", str(directory / "ca.key"), "-CAcreateserial", "-out", str(cert),
          "-days", "7", "-extfile", str(extensions))
    data = {file.name: base64.b64encode(file.read_bytes()).decode()
            for file in (key, cert, directory / "ca.crt")}
    return resource("Secret", "v1", name, ns, type="Opaque", data=data)


def pod_template(image, args, *, account=None, secret=None, memory="128Mi", direct_signers=False):
    container = {"name": "service", "image": image, "imagePullPolicy": "Never",
                 "command": ["python3", "-m", *args],
                 "resources": {"requests": {"cpu": "25m", "memory": "32Mi"}, "limits": {"memory": memory}},
                 "securityContext": {"allowPrivilegeEscalation": False, "capabilities": {"drop": ["ALL"]}}}
    if SCOPE != "odss":
        container["env"] = [{"name": "ODSS_EXPERIMENT_SCOPE", "value": SCOPE}]
    spec = {"automountServiceAccountToken": bool(account),
            "securityContext": {"runAsNonRoot": True, "runAsUser": 65532, "runAsGroup": 65532,
                                "seccompProfile": {"type": "RuntimeDefault"}},
            "containers": [container]}
    if account:
        spec["serviceAccountName"] = account
    if secret:
        spec["volumes"] = [{"name": "tls", "secret": {"secretName": secret}}]
        container["volumeMounts"] = [{"name": "tls", "mountPath": "/tls", "readOnly": True}]
    if direct_signers:
        container.setdefault("env", []).append({"name": "ODSS_SIGNER_ADDRESS_FILE",
                                               "value": f"{ADDRESS_PATH}/signers.json"})
        spec.setdefault("volumes", []).append({"name": ADDRESS_CONFIG, "configMap": {"name": ADDRESS_CONFIG}})
        container.setdefault("volumeMounts", []).append({"name": ADDRESS_CONFIG, "mountPath": ADDRESS_PATH,
                                                        "readOnly": True})
    return spec


def signer_services():
    for index in range(SIGNERS):
        yield resource("Service", "v1", deployment(index), namespace(index // 3), spec={
            "selector": {"odss-index": str(index)}, "ports": [{"name": "mtls", "port": PORT}]})


def signer_addresses(kubectl):
    data = subprocess.check_output([*kubectl, "get", "pods", "-A", "-l", f"odss-scope={SCOPE},odss-index",
                                    "-o", "json"], text=True)
    addresses = {}
    for pod in json.loads(data)["items"]:
        meta, status = pod["metadata"], pod["status"]
        if meta.get("deletionTimestamp") or not any(
            entry["type"] == "Ready" and entry["status"] == "True" for entry in status.get("conditions", [])
        ):
            continue
        index = int(meta["labels"]["odss-index"])
        if index in addresses or meta["namespace"] != namespace(index // 3):
            raise ValueError("multiple ready Pods for a signer or a wrong signer namespace")
        addresses[index] = str(ip_address(status["podIP"]))
    if set(addresses) != set(range(SIGNERS)) or len(set(addresses.values())) != SIGNERS:
        raise ValueError("expected a unique ready Pod address for each signer")
    return {host(i): addresses[i] for i in range(SIGNERS)}


def signer_address_configs(addresses):
    for ns in (CONTROL, *(namespace(site) for site in range(SITES))):
        yield resource("ConfigMap", "v1", ADDRESS_CONFIG, ns, data={"signers.json": json.dumps(addresses)})


def direct_api_endpoint(kubectl):
    data = subprocess.check_output([*kubectl, "-n", "default", "get", "endpointslice",
                                    "-l", "kubernetes.io/service-name=kubernetes", "-o", "json"], text=True)
    endpoints = {(str(ip_address(addr)), str(port["port"]))
                 for item in json.loads(data)["items"]
                 for port in item["ports"] if port["name"] == "https"
                 for endpoint in item["endpoints"] if endpoint["conditions"].get("ready")
                 for addr in endpoint["addresses"]}
    if len(endpoints) != 1:
        raise ValueError("the direct API option needs one ready HTTPS endpoint")
    endpoint, = endpoints
    return endpoint


def sites(image, directory, preview, direct_signers=False):
    for index in range(SIGNERS):
        site = index // 3
        ns, name = namespace(site, preview), deployment(index)
        labels = {**LABEL, "odss-index": str(index)}
        if not preview:
            yield identity_secret(directory, host(index), name, ns)
        spec = pod_template(image, ["experiments.policy_reconfiguration.signer", "--signer", str(index)],
                            secret=None if preview else name, direct_signers=direct_signers and not preview)
        if not preview:
            spec["containers"][0]["readinessProbe"] = {"tcpSocket": {"port": PORT}, "periodSeconds": 2}
            spec["topologySpreadConstraints"] = [{
                "maxSkew": 1, "topologyKey": "kubernetes.io/hostname", "whenUnsatisfiable": "ScheduleAnyway",
                "labelSelector": {"matchLabels": LABEL}}]
        else:
            spec["containers"][0]["command"] = ["python3", "-c", "pass"]
        item = resource("Deployment", "apps/v1", name, ns,
                        spec={"replicas": int(not preview), "selector": {"matchLabels": {"odss-index": str(index)}},
                              "template": {"metadata": {"labels": labels}, "spec": spec}})
        item["metadata"]["labels"] = labels
        yield item


def job(image, name, extra, direct_signers=False, api_endpoint=None):
    spec = pod_template(image, ["experiments.policy_reconfiguration.run", *extra],
                        account="runner", secret=CONTROLLER, memory="512Mi", direct_signers=direct_signers)
    if api_endpoint:
        env = spec["containers"][0].setdefault("env", [])
        env.extend([{"name": "KUBERNETES_SERVICE_HOST", "value": api_endpoint[0]},
                    {"name": "KUBERNETES_SERVICE_PORT", "value": api_endpoint[1]}])
    spec["restartPolicy"] = "Never"
    return resource("Job", "batch/v1", name, CONTROL, spec={
        "backoffLimit": 0, "template": {"metadata": {"labels": LABEL}, "spec": spec}})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kubectl", default="kubectl")
    parser.add_argument("--kubeconfig", required=True)
    parser.add_argument("--context", default="kind-policy-reconfig-20261203")
    parser.add_argument("--image", default="odss-policy:20261203")
    parser.add_argument("--direct-signers", action="store_true",
                        help="use actual signer Pod addresses while keeping certificate DNS identities")
    parser.add_argument("--sync-signer-addresses", action="store_true",
                        help="record addresses after all direct-routing signer Pods are ready")
    parser.add_argument("--direct-api", action="store_true",
                        help="connect the experiment Job to the Kubernetes HTTPS endpoint with normal TLS checks")
    parser.add_argument("--job")
    parser.add_argument("job_args", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if not args.context.startswith("kind-policy-reconfig-"):
        parser.error("use a dedicated policy-reconfig kind context")
    if (args.direct_signers or args.sync_signer_addresses) and SCOPE == "odss":
        parser.error("set a dedicated ODSS_EXPERIMENT_SCOPE for direct signer routing")
    kubectl = [args.kubectl, "--kubeconfig", args.kubeconfig, "--context", args.context]

    def apply(items):
        data = json.dumps({"apiVersion": "v1", "kind": "List", "items": list(items)})
        subprocess.run([*kubectl, "apply", "--server-side", "-f", "-"], input=data, text=True, check=True)

    if args.sync_signer_addresses:
        apply(signer_address_configs(signer_addresses(kubectl)))
        return
    if args.job:
        extra = args.job_args[1:] if args.job_args[:1] == ["--"] else args.job_args
        endpoint = direct_api_endpoint(kubectl) if args.direct_api else None
        apply([job(args.image, args.job, extra, args.direct_signers, endpoint)])
        return
    with TemporaryDirectory(prefix="odss-ephemeral-tls-") as private:
        directory = Path(private)
        make_ca(directory)
        apply(global_resources())
        for preview in (False, True):
            apply(item for site in range(SITES) for item in scopes(site, namespace(site, preview)))
        apply(signer_services())
        if args.direct_signers:
            apply(signer_address_configs({}))
        apply([identity_secret(directory, CONTROLLER, CONTROLLER, CONTROL)])
        for preview in (False, True):
            apply(sites(args.image, directory, preview, args.direct_signers))


if __name__ == "__main__":
    main()

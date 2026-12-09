"""One signer process, with local epoch state and source-to-recipient redistribution."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
import hashlib
import json
import secrets
import socketserver
import ssl
from threading import Lock

from linear import RISTRETTO_ORDER as L, dot
from signing_lab import Ristretto, scalar, secret_rows
from transport_lab import FRAME, receive

from .policy import SIGNERS, SOURCE, host, layout_from_wire
from .wire import Channel, PORT, TIMEOUT, encode, exchange, tls_context


CONTROLLER = "odss-controller"


@dataclass
class Generation:
    rows: list
    donors: tuple = ()
    received: dict = field(default_factory=dict)

    @property
    def ready(self):
        return len(self.received) == len(self.donors)


class Signer:
    def __init__(self, index, client):
        self.index = index
        self.client = client
        self.group = Ristretto()
        self.generations = {}
        self.nonces = {}
        self.donated = set()
        self.lock = Lock()

    def receive(self, payload, peer):
        _, epoch, donor, recipient, keys, width, _ = FRAME.unpack_from(payload)
        if recipient != self.index or donor not in SOURCE or peer != host(donor):
            raise ValueError("unexpected share sender or recipient")
        with self.lock:
            generation = self.generations[epoch]
            if donor not in generation.donors or keys != len(generation.rows) or width != len(generation.rows[0]):
                raise ValueError("unexpected share generation or width")
            fingerprint = hashlib.sha256(payload).digest()
            if donor in generation.received:
                if generation.received[donor] != fingerprint:
                    raise ValueError("changed retransmission")
            else:
                expected = (b"FS01", epoch, donor, recipient, keys, width, keys * width * 32)
                incoming = [[0] * width for _ in range(keys)]
                receive(payload, expected, incoming)
                for previous, update in zip(generation.rows, incoming, strict=True):
                    previous[:] = [(a + b) % L for a, b in zip(previous, update, strict=True)]
                    update[:] = [0] * width
                generation.received[donor] = fingerprint
        return FRAME.pack(b"OK01", epoch, donor, recipient, keys, width, 0)

    def donate(self, request):
        old, new = request["old"], request["epoch"]
        layout = layout_from_wire(request["layout"])
        weights = request["weights"]
        with self.lock:
            source = self.generations[old]
            target = self.generations[new]
            if self.index not in target.donors or new in self.donated or not source.ready:
                raise ValueError("unscheduled or repeated redistribution")
            if len(weights) != len(source.rows[0]) or len(target.rows) != len(source.rows):
                raise ValueError("source weight or batch mismatch")
            self.donated.add(new)
            contributions = [dot(weights, rows, L) for rows in source.rows]
        batch = [secret_rows(layout, value) for value in contributions]
        contributions[:] = [0] * len(contributions)

        def deliver(recipient):
            width = len(layout.rows[recipient])
            data = b"".join(scalar(value) for key in batch for value in key[recipient])
            message = FRAME.pack(b"FS01", new, self.index, recipient, len(batch), width, len(data)) + data
            if recipient == self.index:
                ack = self.receive(message, host(self.index))
                traffic = {"links": 0, "local_share_bytes": len(data), "share_payload_bytes": 0}
            else:
                ack, traffic = exchange(self.client, host(recipient), message)
                traffic.update(links=1, local_share_bytes=0, share_payload_bytes=len(data))
            if ack != FRAME.pack(b"OK01", new, self.index, recipient, len(batch), width, 0):
                raise ValueError(f"bad share acknowledgment from signer {recipient}")
            return traffic

        with ThreadPoolExecutor(max_workers=8) as pool:
            totals = {}
            for entry in pool.map(deliver, range(SIGNERS)):
                for key, value in entry.items():
                    totals[key] = totals.get(key, 0) + value
        for key in batch:
            for rows in key:
                rows[:] = [0] * len(rows)
        return totals

    def status(self, *, measure_rss=False):
        status = {
            "epochs": {str(epoch): {"keys": len(generation.rows), "width": len(generation.rows[0]),
                                   "ready": generation.ready, "received": sorted(generation.received)}
                       for epoch, generation in self.generations.items()},
            "nonce_count": len(self.nonces),
        }
        if measure_rss:
            with open("/proc/self/status", encoding="ascii") as proc:
                status["rss_kib"] = next(int(line.split()[1]) for line in proc if line.startswith("VmRSS:"))
        return status

    def control(self, request):
        command = request["command"]
        epoch = request.get("epoch")
        if command == "donate":
            return self.donate(request)
        with self.lock:
            if command == "status":
                return self.status(measure_rss=request.get("measure_rss", False))
            if command in ("reset", "retain"):
                if command == "retain" and not self.generations[epoch].ready:
                    raise ValueError("the new generation is incomplete")
                keep = self.generations.get(epoch) if command == "retain" else None
                for generation in self.generations.values():
                    if generation is not keep:
                        for row in generation.rows:
                            row[:] = [0] * len(row)
                        generation.received.clear()
                if keep is not None:
                    keep.received.clear()
                    keep.donors = ()
                self.generations = {} if keep is None else {epoch: keep}
                self.nonces = {key: value for key, value in self.nonces.items()
                               if keep is not None and key[0] == epoch}
                self.donated.clear()
                return self.status(measure_rss=request.get("measure_rss", False))
            if command in ("initialize", "prepare"):
                if epoch in self.generations:
                    raise ValueError("generation already exists")
                if command == "initialize":
                    rows = request["shares"]
                    if self.generations or not rows or not rows[0] or any(len(row) != len(rows[0]) or
                            any(not 0 <= value < L for value in row) for row in rows):
                        raise ValueError("invalid initialization")
                    self.generations[epoch] = Generation(rows)
                else:
                    width, keys = request["width"], request["keys"]
                    donors = tuple(request["donors"])
                    if len(self.generations) != 1 or not 1 <= width <= 3 or keys < 1 or donors != SOURCE:
                        raise ValueError("invalid recipient preparation")
                    self.generations[epoch] = Generation([[0] * width for _ in range(keys)], donors)
                return self.status()
            generation = self.generations[epoch]
            if not generation.ready:
                raise ValueError("the requested generation is incomplete")
            index = request["key"]
            if not 0 <= index < len(generation.rows):
                raise ValueError("unknown key index")
            row = generation.rows[index]
            nonce_id = (epoch, index, request["request_id"])
            if command == "commit":
                weights = tuple(request["weights"])
                if nonce_id in self.nonces or len(weights) != len(row) or not any(weights):
                    raise ValueError("invalid signing commitment request")
                nonces = tuple(1 + secrets.randbelow(L - 1) for _ in range(2))
                self.nonces[nonce_id] = (*nonces, weights)
                return {"points": [self.group.base(nonce).hex() for nonce in nonces],
                        "weighted_public": self.group.base(dot(weights, row, L)).hex()}
            if command == "respond":
                d, e, weights = self.nonces.pop(nonce_id)
                z = (d + request["binding"] * e + request["challenge"] * dot(weights, row, L)) % L
                return {"response": z}
        raise ValueError("unknown command")


class SignerServer(socketserver.ThreadingTCPServer):
    allow_reuse_address = True
    daemon_threads = True
    request_queue_size = 128

    def __init__(self, index, bind, port, tls):
        self.signer = Signer(index, tls_context(tls))
        self.context = tls_context(tls, server=True)
        super().__init__((bind, port), SignerHandler)


class SignerHandler(socketserver.BaseRequestHandler):
    def handle(self):
        self.request.settimeout(TIMEOUT)
        try:
            channel = Channel(self.request, self.server.context)
            frame = channel.read_frame()
            peer = channel.peer()
        except (EOFError, ssl.SSLError, OSError):
            return
        try:
            if frame.startswith(b"FS01"):
                reply = self.server.signer.receive(frame, peer)
            elif peer == CONTROLLER:
                reply = encode(self.server.signer.control(json.loads(frame)))
            else:
                raise ValueError("controller identity required")
        except (ValueError, KeyError, IndexError, OSError, EOFError) as exc:
            reply = encode({"error": str(exc)})
        try:
            channel.write_frame(reply)
        except (EOFError, OSError):
            pass


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--signer", required=True, type=int, choices=range(SIGNERS))
    parser.add_argument("--tls", default="/tls")
    parser.add_argument("--bind", default="0.0.0.0")
    parser.add_argument("--port", type=int, default=PORT)
    args = parser.parse_args()
    with SignerServer(args.signer, args.bind, args.port, args.tls) as server:
        server.serve_forever(poll_interval=0.2)


if __name__ == "__main__":
    main()

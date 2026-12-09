"""Mutually authenticated framed transport with TLS record byte accounting."""

import json
from functools import lru_cache
import os
import socket
import ssl
import struct
from pathlib import Path


LENGTH = struct.Struct("!I")
MAX_FRAME = 2 * 1024 * 1024
TIMEOUT = 25
PORT = 8443
ADDRESS_FILE = os.environ.get("ODSS_SIGNER_ADDRESS_FILE")


@lru_cache(maxsize=1)
def signer_addresses():
    return json.loads(Path(ADDRESS_FILE).read_text())


def encode(value):
    return json.dumps(value, separators=(",", ":")).encode()


def tls_context(directory, server=False):
    directory = Path(directory)
    context = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER if server else ssl.PROTOCOL_TLS_CLIENT)
    context.minimum_version = context.maximum_version = ssl.TLSVersion.TLSv1_3
    context.verify_mode = ssl.CERT_REQUIRED
    context.load_cert_chain(directory / "tls.crt", directory / "tls.key")
    context.load_verify_locations(cafile=directory / "ca.crt")
    if server:
        context.num_tickets = 0
    return context


class Channel:
    def __init__(self, sock, context, server_name=None):
        self.socket = sock
        self.inbound = ssl.MemoryBIO()
        self.outbound = ssl.MemoryBIO()
        self.session = context.wrap_bio(self.inbound, self.outbound, server_side=server_name is None,
                                        server_hostname=server_name)
        self.sent = self.received = 0
        self.process(self.session.do_handshake)

    def flush(self):
        while self.outbound.pending:
            data = self.outbound.read()
            self.socket.sendall(data)
            self.sent += len(data)

    def process(self, operation, *args):
        while True:
            try:
                result = operation(*args)
            except ssl.SSLWantReadError:
                self.flush()
                data = self.socket.recv(65536)
                if not data:
                    raise EOFError("closed during the TLS exchange")
                self.received += len(data)
                self.inbound.write(data)
            else:
                self.flush()
                return result

    def read(self, size):
        data = bytearray()
        while len(data) < size:
            chunk = self.process(self.session.read, size - len(data))
            if not chunk:
                raise EOFError("incomplete TLS frame")
            data.extend(chunk)
        return bytes(data)

    def write_frame(self, data):
        if len(data) > MAX_FRAME:
            raise ValueError("outgoing frame too large")
        packet = LENGTH.pack(len(data)) + data
        if self.process(self.session.write, packet) != len(packet):
            raise ValueError("short TLS frame write")

    def read_frame(self):
        size, = LENGTH.unpack(self.read(LENGTH.size))
        if size > MAX_FRAME:
            raise ValueError("incoming frame too large")
        return self.read(size)

    def peer(self):
        names = [value for entry in self.session.getpeercert()["subject"]
                 for field, value in entry if field == "commonName"]
        if len(names) != 1:
            raise ValueError("missing peer identity")
        return names[0]


def exchange(context, endpoint, data, *, port=PORT):
    address = signer_addresses()[endpoint] if ADDRESS_FILE else endpoint
    with socket.create_connection((address, port), timeout=TIMEOUT) as sock:
        sock.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
        channel = Channel(sock, context, endpoint)
        setup = channel.sent + channel.received
        channel.write_frame(data)
        response = channel.read_frame()
        traffic = {"tls_handshake_bytes": setup, "tls_data_bytes": channel.sent + channel.received - setup,
                   "framed_plaintext_bytes": len(data) + len(response) + 2 * LENGTH.size}
    return response, traffic


def call(context, endpoint, command):
    data, _ = exchange(context, endpoint, encode(command))
    result = json.loads(data)
    if "error" in result:
        raise RuntimeError(f"{endpoint}: {result['error']}")
    return result

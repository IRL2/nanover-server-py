"""
A module containing a Extremely Simple Service Discovery client.
"""

import json
from logging import getLogger

import select
import time
from collections.abc import Iterable

from nanover.essd.server import BROADCAST_PORT, configure_reusable_socket
from nanover.essd.servicehub import MAXIMUM_MESSAGE_SIZE, ServiceHub

IP_ADDRESS_ANY = "0.0.0.0"


class DiscoveryClient:
    def __init__(self, address: str | None = None, port: int | None = None):
        if address is None:
            address = IP_ADDRESS_ANY
        if port is None:
            port = BROADCAST_PORT
        self.address = address
        self._connect(port)

    @property
    def port(self):
        return self._socket.getsockname()[1]

    def _connect(self, port):
        self._socket = configure_reusable_socket()

        try:
            self._socket.bind((self.address, port))
        except PermissionError:
            getLogger().exception(f"failed socket.bind({(self.address, port)})")
            raise

    def _check_for_messages(self, timeout):
        socket_list = [self._socket]
        readable, _, exceptional = select.select(socket_list, [], socket_list, timeout)
        if len(exceptional) > 0:
            raise ConnectionError("Exception on socket while checking for messages.")
        return len(readable) > 0

    def _receive_service(self):
        (message, _address) = self._socket.recvfrom(MAXIMUM_MESSAGE_SIZE)
        properties = json.loads(message.decode())
        return ServiceHub(**properties)

    def search_for_services(
        self, search_time: float = 5.0, interval=0.033
    ) -> Iterable[ServiceHub]:
        """
        Searches for and yields services for the given search time.

        :param search_time: Time, in seconds, to search for.
        :param interval: Interval in seconds to wait between checking for new service broadcasts.
        :return: A set of services discovered over the duration.
        """
        services: set[ServiceHub] = set()
        deadline = time.monotonic() + search_time
        while time.monotonic() < deadline:
            time_before_recv = time.monotonic()
            time_remaining = max(deadline - time.monotonic(), 0)
            if self._check_for_messages(timeout=time_remaining):
                service = self._receive_service()
                if service is not None and service not in services:
                    services.add(service)
                    yield service
            time_spent_receiving = time.monotonic() - time_before_recv
            time_remaining = interval - time_spent_receiving
            if time_remaining > 0:
                time.sleep(time_remaining)

    def close(self):
        self._socket.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()

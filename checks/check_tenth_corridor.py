"""Certify the extra right-hand cost band for closed Newton objectives."""

from check_transport_corridor import Q, verify_band


if __name__ == "__main__":
    count = verify_band(
        7,
        Q(".874"),
        tuned=True,
        chord="targeted-signed",
        minimum=".43895",
        maximum=".439",
        floor=".5555",
    )
    assert count == 16002

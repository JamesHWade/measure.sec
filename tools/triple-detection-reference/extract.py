"""Read the detector signals of one injection from an OMNISEC v10 archive.

Usage: python3 -I extract.py ARCHIVE INJECTION_ID OUTPUT.csv

ARCHIVE is an .OmnisecArchiveV20 file, which is a zip file. INJECTION_ID is the
name of one injection in it. The filtered signals are written against volume,
which is the reading number times the flow rate over 5 readings per second.
"""

import csv
import struct
import sys
import zipfile
from array import array

FLOW_RATE_ML_MIN = 0.75
READINGS_PER_S = 5
KEEP_ML = (12.0, 20.1)
CHANNELS = {
    "RI": "ri_mv",
    "RALS": "rals_mv",
    "LALS": "lals_mv",
    "DP": "dp_pa",
    "IP": "ip_kpa",
}


def read_channels(content):
    """Six named channels of 32-bit floats behind a table of names and offsets."""
    if content[:4] != b"GZ1\0":
        raise ValueError("Not an OMNISEC signal file")
    count = struct.unpack_from("<i", content, 52)[0]
    channels = {}
    for index in range(count):
        entry = 56 + 52 * index
        name = content[entry : entry + 32].split(b"\0")[0].decode("ascii")
        size, _, offset = struct.unpack_from("<iii", content, entry + 36)
        values = array("f")
        values.frombytes(content[offset : offset + size])
        if sys.byteorder == "big":
            values.byteswap()
        channels[name] = values
    return channels


def main(archive, injection, output):
    with zipfile.ZipFile(archive) as files:
        channels = read_channels(files.read(f"{injection}.chrome_flt"))
    step = FLOW_RATE_ML_MIN / 60 / READINGS_PER_S
    first, last = (round(limit / step) for limit in KEEP_ML)
    with open(output, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["volume_ml", *CHANNELS.values()])
        for row in range(first, last + 1):
            signals = (f"{channels[name][row]:.7g}" for name in CHANNELS)
            writer.writerow([f"{row * step:.4f}", *signals])


if __name__ == "__main__":
    main(*sys.argv[1:])

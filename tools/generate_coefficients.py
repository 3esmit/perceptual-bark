"""Verify the libpHash-compatible FFT and Bark coefficients, or regenerate with --write.

Use CPython 3.12 on Linux x86-64 with glibc 2.41 to reproduce the original
Rust implementation's math library. Python is not needed to build the crate.
"""

import argparse
import math
from pathlib import Path
import struct


FRAME = 2048
BANDS = 33
OUTPUT = Path(__file__).resolve().parents[1] / "src" / "coefficients.bin"


def bark(hz):
    # Keep the cancellation-resistant asinh identities used by the reference.
    x = hz / 600.0
    root = math.sqrt(1.0 + x * x)
    if x > 2.0:
        return 6.0 * math.log(2.0 * x + 1.0 / (x + root))
    return 6.0 * math.log1p(x + x * x / (1.0 + root))


def coefficients():
    for i in range(FRAME):
        yield 0.54 - 0.46 * math.cos(math.tau * i / (FRAME - 1))
    for trig in (math.sin, math.cos):
        for i in range(FRAME // 2):
            yield trig(math.tau * i / FRAME)

    # libpHash scales bin indices by half the FFT length and ignores bins > 512.
    low = bark(300.0)
    step = (bark(2000.0) - low) / (BANDS - 1)
    for i in range(FRAME // 4 + 1):
        position = bark(i * 8000.0 / (FRAME // 2))
        for band in range(BANDS):
            offset = (position - (low + band * step)) / 1.06
            exponent = min(-2.5 * (offset - 0.5), offset + 0.5, 0.0)
            yield math.pow(10.0, exponent)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    table = b"".join(struct.pack("<d", value) for value in coefficients())
    if args.write:
        OUTPUT.write_bytes(table)
    elif table != OUTPUT.read_bytes():
        raise SystemExit("coefficient table differs from the reference")
    print(f"{len(table) // 8:,} coefficients, {len(table):,} bytes")

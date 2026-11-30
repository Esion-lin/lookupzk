"""Standalone entry point pinned to the 80-bit modulus profile."""
import parameters

# Pin the verifier's configuration before importing any arithmetic or codecs.
parameters.active = parameters.WIDE
from terminal import main

if __name__ == "__main__":
    main()

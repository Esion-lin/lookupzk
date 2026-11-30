"""Fixed public parameter profiles for the two independent verifier entry points."""
from dataclasses import dataclass


@dataclass(frozen=True)
class Profile:
    version: bytes
    q: int
    d: int
    weight: int
    rank: int
    salt: int
    eval_salt: int
    word_bytes: int


REFERENCE = Profile(b"ZSS1", 9223372036854776261, 16, 4, 2, 4, 9, 8)
WIDE = Profile(b"ZSW1", 604675047364162246934437, 128, 32, 16, 32, 97, 10)
active = REFERENCE

SYNCHRONIZED = Profile(b"ZSY1", 195594526207090083434061627077, 256, 64, 17, 38, 42, 13)

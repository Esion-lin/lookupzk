"""Select the smallest encoding satisfying supplied extraction budgets for this protocol."""
import argparse

from parameters import REFERENCE, WIDE, SYNCHRONIZED


def cost(profile, blocks, rounds, public_bound):
    if blocks < 2 or blocks > 4096 or blocks & (blocks-1):
        raise ValueError("blocks must be a power of two between 2 and 4096")
    if not 0 <= rounds <= blocks.bit_length()-1:
        raise ValueError("depth outside block tree")
    t = profile.weight
    h = profile.rank + 8*(profile.rank+1)
    a = profile.salt + 8*profile.eval_salt
    bw = br = 3*(4*t+2)
    if not 0 <= public_bound <= bw:
        raise ValueError("the public block exceeds the input bound")
    for _ in range(rounds):
        bw,br = (1+t)*bw,t*br+(1+t*t)*3
    n = profile.d*((blocks >> rounds)+a)
    shift = t*max(bw,br)
    z = 8*n*shift
    # Round bytes per individual coefficient before multiplying by their count.
    word_bytes = ((2*z).bit_length()+7)//8
    byte_count = 5+(2*rounds+1)*h*profile.d*profile.word_bytes+n*word_bytes
    s,e = 2*t,2*z
    for _ in range(rounds):
        s,e = (2*t)**3*s**3,6*t**3*s**2*e
    return byte_count,s,max(e,s*public_bound),z+2*shift


def select(profile,blocks,multiplier_cap,opening_cap):
    feasible = []
    for depth in range(blocks.bit_length()):
        size,slack,opening,mask = cost(profile,blocks,depth,3*(4*profile.weight+2))
        if slack > multiplier_cap:
            continue
        if opening <= opening_cap and 2*mask < profile.q:
            feasible.append((size,depth))
    return min(feasible) if feasible else None


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", choices=["reference","wide","synchronized"],required=True)
    parser.add_argument("--blocks",type=int,required=True)
    parser.add_argument("--multiplier-cap",type=int)
    parser.add_argument("--opening-cap",type=int)
    args = parser.parse_args()
    profile = {"reference": REFERENCE, "wide": WIDE, "synchronized": SYNCHRONIZED}[args.profile]
    cap = profile.q//2
    result = select(profile,args.blocks,args.multiplier_cap if args.multiplier_cap is not None else cap,
                    args.opening_cap if args.opening_cap is not None else cap)
    print("no depth fits the supplied budgets" if result is None else f"depth={result[1]} bytes={result[0]}")

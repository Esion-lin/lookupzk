"""Small-coefficient trace for the integer inner product of two binary feature vectors."""


def binary_shape(blocks, degree):
    width = 1
    while degree + (2*(width+1)+3)*(2**(width+1)-1) <= blocks*degree:
        width += 1
    if degree + (2*width+3)*(2**width-1) > blocks*degree or width > degree:
        raise ValueError("instance too small for a binary dot product")
    return width, 2**width-1


def check_binary_dot(trace, degree, width, items):
    """Check bit constraints, every multiplication and carry row, and public output."""
    if len(trace) < degree+(2*width+3)*items or any(bit not in (0,1) for bit in trace):
        raise ValueError("invalid binary trace")
    offset = degree
    prev = [0]*width
    for _ in range(items):
        a,b = trace[offset:offset+2]
        carry = trace[offset+2:offset+width+3]
        nxt = trace[offset+width+3:offset+2*width+3]
        if carry[0] != a*b or carry[-1] != 0:
            raise ValueError("binary product or overflow row")
        if any(prev[j]+carry[j] != nxt[j]+2*carry[j+1] for j in range(width)):
            raise ValueError("binary addition row")
        prev = nxt
        offset += 2*width+3
    if trace[:width] != prev or any(trace[width:degree]) or any(trace[offset:]):
        raise ValueError("public output or padding")


def binary_dot(blocks, degree, rng):
    width,items = binary_shape(blocks, degree)
    trace = [0]*degree
    total = 0
    for _ in range(items):
        a,b = rng.randrange(2),rng.randrange(2)
        carry = [a*b]
        bits = []
        for j in range(width):
            s = ((total >> j) & 1)+carry[-1]
            bits.append(s & 1)
            carry.append(s >> 1)
        trace.extend([a,b]+carry+bits)
        total += a*b
    trace.extend([0]*(blocks*degree-len(trace)))
    trace[:width] = [(total>>j)&1 for j in range(width)]
    check_binary_dot(trace,degree,width,items)
    return [tuple(trace[j:j+degree]) for j in range(0,len(trace),degree)]

"""Regenerate the finite excitation digest from the public draw, without NumPy.

Compute many independent exact signed Walsh sums as lanes of Python integers.
Each real component is stored with a bias of 2^61 until the last step.
"""

from hashlib import sha256
from struct import iter_unpack, pack, pack_into, unpack_from


def independent_forcing(size, raw):
    if not 1 <= size <= 1 << 24 or len(raw) < 12 * 32768 + (size + 7) // 8:
        raise ValueError("incomplete draw")
    n = 1 << (size - 1).bit_length()
    stride = min(n, 1024)
    # Every signed sum has magnitude <2^47. The bias prevents any
    # inter-lane borrow, even when two intermediate values are subtracted.
    bias = 1 << 61
    words = pack("<QQ", bias, bias) * stride
    plus = int.from_bytes(words, "little")
    pieces = [bytearray(words) for _ in range(n // stride)]
    for row, x, y in iter_unpack("<III", raw[: 12 * 32768]):
        block, j = divmod(row % n, stride)
        a, b = unpack_from("<QQ", pieces[block], 16 * j)
        pack_into(
            "<QQ", pieces[block], 16 * j, a + 2 * x + 1 - (1 << 32), b + 2 * y + 1 - (1 << 32)
        )
    masks = []
    q = 1
    while q < stride:
        length = 128 * q
        take = ((1 << (stride * 128)) - 1) // ((1 << length) + 1)
        masks.append((length, take, plus & take))
        q *= 2

    def shuffle(record):
        x = int.from_bytes(record, "little")
        for step, lower, fill in masks:
            a, b = x & lower, (x >> step) & lower
            x = (a + b - fill) | ((a + fill - b) << step)
        return x

    for i, x in enumerate(pieces):
        pieces[i] = shuffle(x)
    q = 1
    while q < len(pieces):
        for start in range(0, len(pieces), 2 * q):
            for i in range(start, start + q):
                a, b = pieces[i], pieces[i + q]
                pieces[i], pieces[i + q] = a + b - plus, a + plus - b
        q *= 2
    # A negative sign maps (bias+x) to (bias-x). A final bias change
    # followed by a sign-bit flip yields signed 64-bit two's complement.
    lut = [b"".join(bytes([255 if i & (1 << j) else 0]) * 16 for j in range(8)) for i in range(256)]
    h = sha256()
    h.update(pack("<Hqq", 2, size, 2))
    signs = raw[12 * 32768 :]
    for i in range(0, size, stride):
        m = min(size - i, stride)
        row = pieces[i // stride]
        neg = int.from_bytes(b"".join(lut[s] for s in signs[i // 8 : (i + m + 7) // 8]), "little")
        v = (row & ~neg) | ((2 * plus - row) & neg)
        limbs = (v + 3 * plus) ^ (4 * plus)
        h.update(limbs.to_bytes(16 * stride, "little")[: m * 16])
    return h.hexdigest()

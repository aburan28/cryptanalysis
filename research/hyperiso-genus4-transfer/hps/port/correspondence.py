"""Derive the bitangent <-> tritangent-pair correspondence from the Aronhold
system of the paper (Section 2.1).

The 28 Aronhold-Weber bitangents are listed in the paper in the fixed order
    y0, y1, y2, y0+y1+y2, a_1, a_2, a_3, u0, u1, u2,
    y0+y1+u2, y0+y2+u1, y1+y2+u0,
    (3)_i (i=1..3), (4)_i, (5)_i, (6)_i, (7)_i
and the paper attaches to them the odd theta characteristics
    alpha_1..alpha_4, alpha_5..alpha_7, alpha_23, alpha_13, alpha_12,
    alpha_34, alpha_24, alpha_14,
    alpha_{1(4+i)}, alpha_{2(4+i)}, alpha_{3(4+i)},
    alpha_67, alpha_57, alpha_56,  alpha_45, alpha_46, alpha_47.

Farkas' lemma lifts a genus-3 characteristic delta = (da,db) to the genus-4
pair ((0,da;0,db), (0,da;1,db)), whose difference is eta.  Matching this lift
with the ten tritangent characteristics of reconstruction.m gives, for each
tritangent pair, the corresponding bitangent.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

# Aronhold system, doubled (integer entries, i.e. 2*alpha)
ALPHA = {
    1: ((1, 1, 1), (1, 1, 1)),
    2: ((0, 0, 1), (0, 1, 1)),
    3: ((0, 1, 1), (0, 0, 1)),
    4: ((1, 0, 1), (1, 0, 0)),
    5: ((1, 0, 0), (1, 0, 1)),
    6: ((1, 1, 0), (0, 1, 0)),
    7: ((0, 1, 0), (1, 1, 0)),
}

# order of the 28 bitangents as in the paper / curve.bitangents_from_moduli
LABELS = (["a1", "a2", "a3", "a4"] + ["a5", "a6", "a7"] +
          ["a23", "a13", "a12"] + ["a34", "a24", "a14"] +
          ["a15", "a16", "a17"] + ["a25", "a26", "a27"] +
          ["a35", "a36", "a37"] + ["a67", "a57", "a56"] +
          ["a45", "a46", "a47"])


def char_of_label(lab):
    if len(lab) == 2:
        return ALPHA[int(lab[1])]
    i, j = int(lab[1]), int(lab[2])
    a = tuple((ALPHA[i][k][t] + ALPHA[j][k][t]) % 2 for k in range(2) for t in range(3))
    return (a[0:3], a[3:6])


def is_odd(ch):
    a, b = ch
    return sum(a[t] * b[t] for t in range(3)) % 2 == 1


def farkas_pair(ch):
    """Genus-3 characteristic -> the genus-4 pair (delta1, delta2)."""
    a, b = ch
    return (tuple([0] + list(a) + [0] + list(b)),
            tuple([0] + list(a) + [1] + list(b)))


TRITANGENTSYS = [
    [[0, 1, 1, 0, 0, 1, 0, 0], [0, 1, 1, 0, 1, 1, 0, 0]],
    [[0, 1, 0, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 1, 0, 0]],
    [[0, 1, 0, 1, 0, 1, 0, 0], [0, 1, 0, 1, 1, 1, 0, 0]],
    [[0, 1, 1, 1, 0, 1, 0, 0], [0, 1, 1, 1, 1, 1, 0, 0]],
    [[0, 1, 0, 1, 0, 1, 1, 0], [0, 1, 0, 1, 1, 1, 1, 0]],
    [[0, 1, 0, 0, 0, 1, 1, 0], [0, 1, 0, 0, 1, 1, 1, 0]],
    [[0, 1, 0, 0, 0, 1, 1, 1], [0, 1, 0, 0, 1, 1, 1, 1]],
    [[0, 1, 1, 1, 0, 1, 1, 1], [0, 1, 1, 1, 1, 1, 1, 1]],
    [[0, 1, 0, 0, 0, 1, 0, 1], [0, 1, 0, 0, 1, 1, 0, 1]],
    [[0, 1, 1, 0, 0, 1, 0, 1], [0, 1, 1, 0, 1, 1, 0, 1]],
]


def main():
    chars = [char_of_label(l) for l in LABELS]
    print("all 28 characteristics odd:", all(is_odd(c) for c in chars))
    print("all distinct:", len(set(chars)) == 28)
    # correspondence
    table = {}
    for lab, ch in zip(LABELS, chars):
        table[ch] = lab
    print("\n tritangent pair -> genus-3 char -> bitangent label -> list index")
    idx = []
    for k, (c1, c2) in enumerate(TRITANGENTSYS):
        # recover delta: delta1 = (0, a; 0, b)
        assert c1[0] == 0 and c2[0] == 0
        assert c1[4] == 0 and c2[4] == 1
        a = tuple(c1[1:4])
        b = tuple(c1[5:8])
        assert tuple(c2[1:4]) == a and tuple(c2[5:8]) == b
        lab = table.get((a, b))
        pos = LABELS.index(lab) if lab else None
        idx.append(pos)
        print("  %2d  %s  %-5s  %s" % (k, (a, b), lab, pos))
    print("\nderived list indices:", idx)
    print("Magma's hardcoded 0-based:", [9, 22, 3, 19, 16, 8, 11, 0, 4, 10])
    print("match:", idx == [9, 22, 3, 19, 16, 8, 11, 0, 4, 10])
    return idx


if __name__ == "__main__":
    main()

"""Rational closed-tail comparison coupling the initial states to the cost."""

from fractions import Fraction as Q
from pathlib import Path
from check_closed_rays import one
from check_reverse_domain import check_domain


def main():
    check_domain()
    root = Path(__file__).resolve().parent / "ray_certificates"
    bottom, top = Q(".873125"), Q(".87315625")
    trial = tuple(map(Q, [".38",".42",".28",".31773"]))
    assert trial[0]**2+trial[1]**2 < Q(".567")**2
    rows = [
        (".37",".666",".63",".5015","0"),
        (".39",".654",".92",".5288","0"),
        (".40",".63","1.057",".537","0"),
        (".41",".602","1.185",".541",".00014"),
        (".42",".581","1.292",".5448",".00013"),
        (".43",".565","1.382",".5486",".00017"),
        (".44",".539","1.518",".5522","0"),
        (".46",".522","1.614",".5558","0"),
        (".50",".474","1.975",".5628","0"),
        (".57",".518","1.53",".5758","0"),
    ]
    boxes = (3413,5228,5784,9618,22911,11075,7640,5817,3772,2058)
    lo = Q(".31")
    total = 0
    for i, row in enumerate(rows):
        hi,mu,v,floor,shift = map(Q,row)
        assert lo < hi
        count = one(root/f"mid{i}.txt",top,lo,hi,mu,v,bottom=bottom,trial=trial,
                    cap=Q(".904"),second_length_cap=Q("2.66"),
                    linked_floor=floor,shift=shift)
        assert count == boxes[i]
        print(f"mid{i}",count,"terminal boxes",flush=True)
        total += count
        lo = hi
    assert lo == Q(".57")
    print(total,"boxes on the linked first-comparison domain.",flush=True)


if __name__ == "__main__":
    main()

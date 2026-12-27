"""Closed-tail checks using cost-dependent motion exclusions and retuned trials."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from check_closed_rays import one
from check_coupled_rays import log_hi
from check_reverse_domain import check_domain


ROWS = [
    (".31",".37",".666",".63",".5015",".4013",".3606",".0007"),
    (".37",".39",".654",".92",".5288",".3915",".3887",".00035"),
    (".39",".40",".63","1.057",".537",".3868",".4009",".00022"),
    (".40",".41",".602","1.185",".541",".3838",".4086",".000146"),
    (".41",".42",".581","1.292",".5448",".3820",".4132",".000134"),
    (".42",".43",".565","1.382",".5486",".3780",".4232",".00019"),
    (".43",".44",".539","1.518",".5522",".3751",".4300",".00025"),
    (".44",".46",".522","1.614",".5558",".3711",".4401",".00040"),
    (".46",".50",".474","1.975",".5628",".3630",".4580",".001"),
    (".50",".57",".518","1.53",".5758",".3481",".4906",".002"),
]
BOTTOM = Q(".87315625")


def check_band(i, top, count, retuned=None, *, cost_cap=None, alternate=False):
    lo,hi,old_mu,old_v,floor,alpha,beta,shift = map(Q,ROWS[i])
    if cost_cap is not None:
        assert Q(cost_cap) <= hi
        hi = Q(cost_cap)
    assert lo < hi
    rho = Q(".28")
    spline_top = None
    if retuned is not None:
        alpha,beta,rho,shift = map(Q,retuned)
        spline_top = BOTTOM
    k = 2-old_mu*old_v
    mu = old_mu*Q(".42")/beta
    v = (2-k)/mu
    scale = 10**12
    squared = (alpha**2+beta**2)*scale**2
    radius = Q(1+isqrt(squared.numerator//squared.denominator),scale)
    assert radius < Q(".61")
    fee = log_hi(1/(1-radius))-radius+log_hi(1/(1-rho))-rho
    suffix = "-reachable" if alternate else ""
    path = Path(__file__).resolve().parent/"ray_certificates"/f"mid{i}{suffix}.txt"
    found = one(path,top,lo,hi,mu,v,bottom=BOTTOM,trial=(alpha,beta,rho,fee),
                cap=Q(".904"),second_length_cap=Q("2.66"),linked_floor=floor,
                shift=shift,spline_top=spline_top,arc_reachability=True)
    assert found == count, (i,top,found,count)
    print(f"mid{i}",top,found,"terminal boxes",flush=True)


def main():
    check_domain()
    full = (2148,4139,4303,9021,29815,12712,6648,5316,3543,2005)
    for i, count in enumerate(full):
        retuned = (".37929",".41961",".279643",".000057") if i == 4 else None
        check_band(i,Q(".8731875"),count,retuned)
    print(sum(full),"boxes certify all cost bands at 0.8731875.",flush=True)
    partial = [
        (0,2198,None,None,False),
        (1,5955,(".38876258",".39636009",".278867","-.00040"),None,True),
        (2,23590,(".38563477",".40436376",".27929552",".000185"),".3995",True),
        (7,16375,(".37405073",".43277927",".2784213",".00013"),None,False),
        (8,3954,None,None,False),
        (9,1990,None,None,False),
    ]
    total = 0
    for i,count,retuned,cost_cap,alternate in partial:
        check_band(i,Q(".874"),count,retuned,cost_cap=cost_cap,alternate=alternate)
        total += count
    print(total,"boxes certify q <= 0.3995 or q >= 0.44 at 0.874.",flush=True)


if __name__ == "__main__":
    main()

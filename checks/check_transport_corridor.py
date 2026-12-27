"""Rational initial and motion checks with the diagonal chord loss."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from check_closed_rays import one
from check_coupled_rays import log_hi
from check_reachable_midpoint import ROWS
from check_reverse_domain import check_domain

BOTTOM = Q(".8731875")
TOP = Q(".87325")

TUNED = {
    2: (".38563477",".40436376",".27929552",".000185"),
    3: (".38255",".41195",".27960",".000099"),
    4: (".37929",".41961",".279643",".000075"),
    5: (".3769",".4260",".27944",".000125"),
    6: (".376805",".426186",".27908495",".000195"),
    7: (".37405073",".43277927",".2784213",".00013"),
}


def verify_band(i, top, *, tuned=False, add="0", chord=False, minimum=None, maximum=None,
                floor=None):
    lo,hi,old_mu,old_v,old_floor,alpha,beta,shift = map(Q, ROWS[i])
    lo = Q(minimum) if minimum is not None else lo
    hi = Q(maximum) if maximum is not None else hi
    floor = Q(floor) if floor is not None else old_floor
    assert lo < hi
    rho, knots = Q(".28"), None
    if tuned:
        alpha,beta,rho,shift = map(Q,TUNED[i])
        knots = Q(".87315625")
    k = 2-old_mu*old_v
    mu = old_mu*Q(".42")/beta
    v = (2-k)/mu
    norm = (alpha**2+beta**2)*10**24
    radius = Q(isqrt(norm.numerator//norm.denominator)+1,10**12)
    assert radius < Q(".61")
    fee = log_hi(1/(1-radius))-radius+log_hi(1/(1-rho))-rho
    path = Path(__file__).resolve().parent/"ray_certificates"/f"mid{i}.txt"
    count = one(path,top,lo,hi,mu,v,bottom=BOTTOM,trial=(alpha,beta,rho,fee),
                cap=Q(".904"),second_length_cap=Q("2.66"),linked_floor=floor,
                shift=shift,spline_top=knots,arc_reachability=True,joint_motion=True,
                start_gap=chord,final_gamma_add=Q(add))
    print(f"mid{i} {top} [{lo}, {hi}]: {count} terminal boxes",flush=True)
    return count


def main():
    check_domain()
    count = 0
    for i in range(10):
        tuned = i in (3,4,5,6)
        add = ".00001" if i==4 else ".00015" if tuned else "0"
        maximum = ".4198" if i==4 else None
        minimum, floor = (".4198",".5485") if i==5 else (None,None)
        count += verify_band(i,TOP,tuned=tuned,add=add,chord=i in (4,5),
                             minimum=minimum,maximum=maximum,floor=floor)
    assert count == 118568
    print(count,"terminal boxes certify the full threshold",TOP,flush=True)
    count = verify_band(2,Q(".874"),tuned=True,add=".0013",chord=True,maximum=".3998")
    count += verify_band(7,Q(".874"),tuned=True,chord=True,minimum=".439",floor=".5555")
    assert count == 92121
    print(count,"terminal boxes extend the certified bands at 0.874.",flush=True)


if __name__ == "__main__":
    main()

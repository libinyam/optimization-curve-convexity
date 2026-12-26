"""Rational arithmetic for the bidirectional Dikin comparison example."""

from fractions import Fraction as Q
from check_axial_bound import log_lo


def main():
    length = Q(1, 2)
    area = Q(67, 100)
    x = Q(7, 20)
    value_bound = log_lo((1+length-x)/(1-x))-length+area*(length/2-x)
    slope = length/((1-x)*(1+length-x))-area
    assert min(value_bound+slope*(b-x) for b in (0,length)) > Q(".003")
    # The exterior gaps decrease to v=0 and increase from v=T.
    assert 2-area-1-1/(1+length)<0
    assert length/(1-length)-area>0
    assert 2*(1/(1-length/2)-1)==Q(2,3)<area
    print("Both full Dikin comparisons have gap > 0.003. The area condition fails.")


if __name__ == "__main__":
    main()

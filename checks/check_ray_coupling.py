"""Joint start-state cuts from the first endpoint metric and second ray."""

from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from check_axial_bound import log_lo
from check_coupled_rays import ceil_frac, log_hi
from check_diagonal_interpolation import signed_stationarity_upper, stratified_constant
from check_reachable_rays import coordinates, sqrt_upper


@lru_cache(maxsize=4096)
def omega_inverse_upper(target):
    """Outward inverse of omega on the range needed by the start states."""
    grid = 4096
    lo,hi = 0,8*grid
    assert 8-log_hi(Q(9)) >= target
    while hi-lo>1:
        j = (lo+hi)//2
        x = Q(j,grid)
        if x-log_hi(1+x) >= target:
            hi = j
        else:
            lo = j
    return Q(hi,grid)


def second_cost_upper(v,r):
    p = 1+2*r-v
    assert p>0 and 0<=r<=v
    logarithm = log_hi(p) if p>=1 else -log_lo(1/p)
    return logarithm+(1+2*r)/p-(1+3*r)/(1+r)


def second_gradient_lower(low,high,cost):
    """Lower bound on v*z1 throughout a length interval from its sharp band."""
    grid = 4096
    left = max(0,ceil_frac(grid*(high-1)/2))
    right = (grid*low).__floor__()
    if right<=left or second_cost_upper(high,Q(right,grid))>cost:
        return cost+low-log_hi(1+low)
    while right-left>1:
        middle = (left+right)//2
        if second_cost_upper(high,Q(middle,grid)) <= cost:
            right = middle
        else:
            left = middle
    switch = Q(right,grid)
    return max(cost+low-log_hi(1+low),
               low*(1+1/(1+2*switch-low)-2/(1+switch)))


@lru_cache(maxsize=4096)
def second_length_upper(q,budget,r,limit):
    """Use the same forward trial with the sharp scalar second-ray band."""
    # A mesh upper bound from the increasing q+omega(v)+r*v.
    grid = 1000
    lo,hi = 0,ceil_frac(limit*grid)
    while hi-lo>1:
        j = (lo+hi)//2
        v = Q(j,grid)
        if q+v-log_hi(1+v)+r*v>budget:
            hi = j
        else:
            lo = j
    upper = min(limit,Q(hi,grid))
    # Exclude a bounded number of short bands using the sharp gradient.
    for _ in range(12):
        lower = upper-Q(".005")
        if lower<=0 or second_gradient_lower(lower,upper,q)+r*lower<=budget:
            break
        upper = lower
    return upper


def exp_upper(x):
    assert 0<=x<1
    poly = sum(x**j/factorial(j) for j in range(7))
    return poly+x**7/(factorial(7)*(1-x/8))


def shear_excludes(box,q0,q1,T,trial,floor,limit,*,partitioned=False):
    """Exclude all first-ray lengths at most T, with no new off-ray trial."""
    (a0,a1),_,_ = box
    alpha,beta,r,fee = trial
    U0,U1,_,V1 = coordinates(box)
    if U0<=T or V1<=0:
        return False
    budget = (q1+fee-alpha*a0)*V1/beta
    if budget<=0:
        return True
    v_bound = second_length_upper(q0,Q(ceil_frac(budget*5000),5000),r,limit)
    if v_bound<floor:
        return True
    pairing = a0*(U0-T)
    signed = pairing-budget
    moment = a1*T-q0
    if moment<0:
        return True
    J = omega_inverse_upper(Q(ceil_frac(moment*10000),10000))
    defect = q1-a0+log_hi(1+a0)
    if defect<0:
        return True

    def excludes(v_lo,v_hi,gradient_cap=None):
        transverse = max(Q(0),r+signed/v_hi) if signed>=0 else Q(0)
        if gradient_cap is not None:
            transverse = max(transverse,pairing/v_hi-gradient_cap)
        rho_sq = (J**2-transverse**2)/a0**2
        z = (1+a1)**2*rho_sq
        if z<1:
            return True
        x = sqrt_upper(log_hi(z)*defect/2)
        if x>=1:
            return False
        E = (1+a1)*exp_upper(x)
        if E*V1<v_lo:
            return True
        # Both factors here use the same band for the second length.
        cap = (rho_sq*E**2-1)*(1-(v_lo/(V1*E))**2)
        return cap<0 or (U0-T)**2>V1**2*cap

    if excludes(floor,v_bound):
        return True
    if not partitioned:
        return False
    _,(t0,_),_ = box
    R0 = t0/(1-t0)
    second_cost_hi = a1*U1-R0+log_hi(1+R0)-q0
    if second_cost_hi<q0:
        return True
    if second_cost_hi>4:
        return False
    gradient_cap = omega_inverse_upper(Q(ceil_frac(second_cost_hi*10000),10000))
    nodes = [floor+(v_bound-floor)*j/8 for j in range(9)]
    return all(excludes(l,h,gradient_cap) for l,h in zip(nodes,nodes[1:]))


def coupled_loss(box,q0,q1,T0,T1,trial,floor,limit,*,desired=None,signed=False):
    """Positive stationarity loss using the shared first-endpoint state."""
    (a0,a1),(t0,t1),(w0,w1) = box
    R0,R1 = t0/(1-t0),t1/(1-t1)
    x,y = 2*w1/(1+w1*w1),(1-w0*w0)/(1+w0*w0)
    if R0<T1*x:
        return Q(0)
    A = t0-a1*x
    A *= R1 if A<0 else R0
    B = a0-t1*x
    if A>=0 or B<=0:
        return Q(0)
    lower,upper = Q((50*R0).__floor__(),50),Q(ceil_frac(50*R1),50)
    gaps = (desired,) if desired else map(Q,(".0002",".0001",".000075",".00005",".000025",
                                             ".0000125",".00000625",".000003125"))
    for gap in gaps:
        C = sqrt_upper(gap*stratified_constant(lower,upper,gap))
        if B<=C*y:
            continue
        necessary = min(T1,-A/(B-C*y))
        if signed:
            for _ in range(2):
                gamma = (R0/necessary-x)/y
                C = min(C,signed_stationarity_upper(lower,upper,gamma,gap))
                necessary = min(necessary,-A/(B-C*y))
        if necessary<T0 or shear_excludes(box,q0,q1,necessary,trial,floor,limit,partitioned=signed):
            return gap
    return Q(0)


def check_retained_middle_box():
    from check_chord_gap import chord_gap

    box = [tuple(map(Q,interval)) for interval in (
        (".8739968",".874"),(".7627482",".7627500"),(".6683978",".6683990"))]
    q0,q1 = map(Q,(".40998",".41"))
    alpha,beta,r = map(Q,(".38255",".41195",".27960"))
    radius = sqrt_upper(alpha*alpha+beta*beta)
    fee = log_hi(1/(1-radius))-radius+log_hi(1/(1-r))-r
    trial = (alpha,beta,r,fee)
    assert chord_gap(box,q0,q1,refined=True) == 0
    assert shear_excludes(box,q0,q1,Q(".88"),trial,Q(".541"),Q("2.66"))
    coupling = (trial,Q(".541"),Q("2.66"))
    assert chord_gap(box,q0,q1,refined=True,coupling=coupling) >= Q(1,320000)
    assert chord_gap(box,q0,q1,refined=True,coupling=coupling,desired=Q(".000003")) == Q(".000003")
    print("A retained middle-cost box has a coupled diagonal loss above 1/320000.")


def check_frame_change():
    import sympy as sp

    w,R,T,B,rho = sp.symbols("w R T B rho", positive=True)
    x,y = 2*w/(1+w*w),(1-w*w)/(1+w*w)
    V = R*y
    S = (R*x-T)/V
    rotate = sp.Matrix([[x,-y],[y,x]])
    second_frame = sp.Matrix([[S/B,rho],[-1/B,0]])
    columns = rotate*second_frame
    chord = B*V*columns[:,0]
    assert all(sp.cancel(s)==0 for s in chord-sp.Matrix([R-T*x,-T*y]))
    a,A,G,z = sp.symbols("a A G z", real=True)
    first_gradient = sp.Matrix([0,B*z])
    last_gradient = sp.Matrix([-a+A*x+G*y,-A*y+G*x])
    assert sp.cancel(first_gradient.dot(second_frame[:,0])+z) == 0
    assert sp.cancel((last_gradient-first_gradient).dot(second_frame[:,1])
                     -rho*(-a+x*A+y*G)) == 0
    print("Common terminal Hessian directions and gradient components verified.")


def check_signed_partition():
    from check_chord_gap import chord_gap

    box = [tuple(map(Q,interval)) for interval in (
        (".8739968",".874"),(".7855910",".7855928"),(".6951847",".6951857"))]
    q0,q1 = map(Q,(".4388",".43882"))
    alpha,beta,r = map(Q,(".37405073",".43277927",".2784213"))
    radius = sqrt_upper(alpha*alpha+beta*beta)
    fee = log_hi(1/(1-radius))-radius+log_hi(1/(1-r))-r
    coupling = ((alpha,beta,r,fee),Q(".5554"),Q("2.66"))
    desired = Q(1,50000)
    assert chord_gap(box,q0,q1,refined=True,coupling=coupling,desired=desired) == 0
    assert chord_gap(box,q0,q1,refined=True,coupling=coupling,desired=desired,signed=True) == desired
    (_,a),(_,t),(_,w) = box
    x = 2*w/(1+w*w)
    R = t/(1-t)
    # At the largest a and x, J is increasing up to the radius cap here.
    assert t<=a*x
    J_hi = (a*x-1)*R+log_hi(1+R)
    assert J_hi<2*q1
    assert J_hi-desired<2*q0
    print("The loss above 1/50000 excludes an entire retained right-cost start box.")


if __name__ == "__main__":
    check_retained_middle_box()
    check_frame_change()
    check_signed_partition()

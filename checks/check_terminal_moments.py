"""Outward rational checks for a single terminal metric of two Newton rays."""

from fractions import Fraction as Q
from check_axial_bound import log_lo, sqrt_lo
from check_coupled_rays import ceil_frac, log_hi
from check_exact_witness import Box
from check_gram_elimination import dual_mass_upper, quartic_tangent
from check_ray_coupling import exp_upper, omega_inverse_upper
from check_reachable_rays import sqrt_upper
from check_schur_rigidity import envelope_radius, radius_interval

PRECISION = 10**10


def intersect(a, b):
    low, high = max(a.lo,b.lo), min(a.hi,b.hi)
    return Box(low,high) if low<=high else None


def absolute_min(x):
    return max(x.lo,-x.hi,Q(0))


def square(x):
    return Box(absolute_min(x)**2,max(x.lo*x.lo,x.hi*x.hi))


def outward_log(x):
    assert x.lo>0
    upper = log_hi(x.hi) if x.hi>=1 else -log_lo(1/x.hi)
    return Box(log_lo(x.lo),upper)


def omega(x):
    lo,hi = max(x.lo,0),max(x.hi,0)
    return Box(max(Q(0),lo-log_hi(1+lo)),hi-log_lo(1+hi))


def norm_cap(cost):
    if cost.hi<0:
        return None
    upper = Q(ceil_frac(max(Q(0),cost.hi)*100000),100000)
    if upper==0:
        return Q(0)
    if upper>4:
        # Nothing in the verified fixture uses this branch.
        return max(Q(8),2*upper)
    return omega_inverse_upper(upper)


def dual_interval(D0,D1,c0,c1,s):
    """Return the necessary off-diagonal interval for one dual radius."""
    if s==0:
        if absolute_min(c0)>0 or absolute_min(c1)>0:
            return None
        edge = sqrt_upper(D0.hi*D1.hi)
        return Box(-edge,edge)
    d0,d1 = D0-square(c0)/(s*s), D1-square(c1)/(s*s)
    if d0.hi<0 or d1.hi<0:
        return None
    width = sqrt_upper(d0.hi*d1.hi)
    return c0*c1/(s*s)+Box(-width,width)


def common_gram(D0,D1,rows):
    edge = sqrt_upper(D0.hi*D1.hi)
    out = Box(-edge,edge)
    for c0,c1,s in rows:
        admissible = dual_interval(D0,D1,c0,c1,s)
        if admissible is None:
            return None
        out = intersect(out,admissible)
        if out is None:
            return None
    return out


def moment_lower(R,P,A):
    """Lower bound for the minimum reverse moment with the axial mass fixed."""
    d,C = (R+P-1)/2,A+1-1/P
    product = max(Q(0),d.hi)*max(Q(0),C.hi)
    correction = 8/(1+sqrt_lo(1+8/product)) if product else Q(0)
    return (A+outward_log(P)+2*d/P).lo-correction


def envelope(R,P,A,forward,reverse,*,schur_profile=False):
    """Bound the centered weight and the total curvature surplus."""
    if absolute_min(P-1)>R.hi:
        return None
    M = (1+P+R)/2
    Astar = 1+1/P-2/M
    Fstar = R-2-outward_log(P)+2*P/M
    Zstar = R/P-2+outward_log(P)+2/M
    if A.hi<Astar.lo or forward.hi<Fstar.lo or reverse.hi<Zstar.lo:
        return None
    lower = 1+P-R
    if lower.lo>0 and A.lo>(4/lower-1-1/P).hi:
        return None
    if (reverse.hi<moment_lower(R,P,A)
            or forward.hi<moment_lower(R/P,1/P,P*A)):
        return None
    surplus = min((A-Astar).hi,((forward+reverse-Fstar-Zstar)/R).hi)
    if surplus<0:
        return None
    # A positive endpoint reciprocal forces positive clipped scales.
    Istar = 1/P-1/M
    Istar = Box(max(Istar.lo,0),max(Istar.hi,0))
    c = M-1
    log_scale = sqrt_upper(R.hi*A.hi)
    pieces = 1+int(log_scale)
    radius = exp_upper(log_scale/pieces)**pieces
    radius = Q(ceil_frac(radius*PRECISION),PRECISION)
    term = (omega(c)+omega((R-c)/P)).hi
    loss_per_radius = 2*(sqrt_upper(M.hi*surplus*term)+R.hi*surplus)
    if schur_profile:
        forward_radius = envelope_radius(M,outward_log(M),outward_log(M/P),surplus,radius)
        terminal_radii = radius_interval(log_scale,outward_log(P))
    else:
        forward_radius,terminal_radii = radius,None
    return Istar,loss_per_radius,radius,forward_radius,terminal_radii


def restrict_centered(t,I,loss,G,k_of_t,t_of_k):
    if absolute_min(G-I*k_of_t(t))>loss:
        return None
    if I.lo==0:
        return t
    k = (G+Box(-loss,loss))/I
    return intersect(t,t_of_k(k))


def restrict_schur(t,determinant,scale,rad):
    """Restrict t via B^2=(determinant-t^2)/scale."""
    low,high = rad
    cap2 = (determinant-scale*low**2).hi
    if cap2 < 0:
        return None
    cap = sqrt_upper(cap2)
    t = intersect(t,Box(-cap,cap))
    if t is None:
        return None
    floor2 = (determinant-scale*high**2).lo
    if floor2 <= 0:
        return t
    if floor2 > square(t).hi:
        return None
    floor = sqrt_lo(floor2)
    if t.lo >= 0:
        return intersect(t,Box(floor,max(floor,t.hi)))
    if t.hi <= 0:
        return intersect(t,Box(min(-floor,t.lo),-floor))
    # When the interval straddles zero, retain the hull of both pieces.
    return t


def symmetric_trial_cap(R,P,A,forward):
    """Upper Schur radius from symmetric start-ball trials on a closed chord."""
    upper2 = None
    for s,w in ((Q(0),Q(1,2)),(Q(21,100),Q(9,20)),(Q(23,100),Q(5,8))):
        radius = sqrt_upper(s*s+w*w)
        fee = log_hi(1/(1-radius))-radius
        norm = norm_cap(-forward+A*(R-s)+fee)
        if norm is None:
            return Q(0)
        cap2 = (norm*norm-square((R-s)/P).lo)/(w*w)
        if cap2 <= 0:
            return Q(0)
        upper2 = cap2 if upper2 is None else min(upper2,cap2)
    return sqrt_upper(upper2)


def trial_radius_interval(R,P,A,forward,reverse):
    high = symmetric_trial_cap(R,P,A,forward)
    back = symmetric_trial_cap(R/P,1/P,P*A,reverse)
    return (1/back,high) if back > 0 and high > 0 else None


def terminal_box(a,R,x,y,q,T,rho,v,m,A,P,pi,epsilon,*,
                 dual_chord=False,pointwise_schur=False,schur_profile=False,dikin_radii=False):
    """Necessary test for one shared state, with no independent Hessian choices."""
    U = R*x
    J = R*A-a*U
    Q2 = a*U-q-omega(R)-epsilon
    if Q2.hi<q.lo or (m-Q2).hi<0:
        return "cost"
    D0,D1 = (R/P)**2,(v/pi)**2
    forward0,forward1 = omega(R)+epsilon,m-Q2
    I0 = envelope(R,P,A,forward0,q+Q2+J,schur_profile=schur_profile)
    I1 = envelope(v,pi,m/v,forward1,Q2,schur_profile=schur_profile)
    if I0 is None or I1 is None:
        return "scalar"
    s0,s1 = norm_cap(forward0),norm_cap(forward1)
    if s0 is None or s1 is None:
        return "dual cost"
    Gd = a*y+(R-T*x)*(A-a*x)/(T*y)
    G2 = rho*J/T
    if dual_chord:
        start0 = square(A)+square(Gd)
        start1 = square(m/v)+square(G2)
        s0 = dual_mass_upper(Box(sqrt_lo(start0.lo),sqrt_upper(start0.hi)),(R*A).hi,s0)
        s1 = dual_mass_upper(Box(sqrt_lo(start1.lo),sqrt_upper(start1.hi)),m.hi,s1)
    pairs = ((R*A,a*(U-T),s0),(J+m,m,s1))
    t = common_gram(D0,D1,pairs)
    if t is None:
        return "common dual metric"
    if schur_profile or dikin_radii:
        rad0,rad1 = I0[4],I1[4]
        if dikin_radii:
            b0 = trial_radius_interval(R,P,A,forward0,q+Q2+J)
            b1 = trial_radius_interval(v,pi,m/v,forward1,Q2)
            if b0 is None or b1 is None:
                return "symmetric Dikin trial"
            rad0 = b0 if rad0 is None else (max(rad0[0],b0[0]),min(rad0[1],b0[1]))
            rad1 = b1 if rad1 is None else (max(rad1[0],b1[0]),min(rad1[1],b1[1]))
        if rad0[0] > rad0[1] or rad1[0] > rad1[1]:
            return "inconsistent terminal radii"
        t = restrict_schur(t,D0*D1,D0*(T*y)**2,rad0)
        if t is None:
            return "diagonal terminal radius band"
        t = restrict_schur(t,D0*D1,D1*(T/rho)**2,rad1)
        if t is None:
            return "second-ray terminal radius band"
    # T,y and both squared lengths are positive inputs here.
    for _ in range(2):
        schur0 = ((D1-square(t)/D0)/(T*y)**2).hi
        if schur0<=0:
            return "diagonal terminal Schur radius"
        u,e,b,cap,_ = I0
        loss = e*min(cap,sqrt_upper(sqrt_upper(schur0)*b))
        t = restrict_centered(t,u,loss,Gd,
            lambda h:(R-T*x-R*h/D0)/(T*y),
            lambda k:D0*(R-T*x-T*y*k)/R)
        if t is None:
            return "diagonal centered transport"
        schur1 = ((rho/T)**2*(D0-square(t)/D1)).hi
        if schur1<=0:
            return "second-ray terminal Schur radius"
        u,e,b,cap,_ = I1
        loss = e*min(cap,sqrt_upper(sqrt_upper(schur1)*b))
        t = restrict_centered(t,u,loss,G2,
            lambda h:(rho*v/T)*(h/D1-1),
            lambda k:D1*(1+T*k/(rho*v)))
        if t is None:
            return "second-ray centered transport"
    if pointwise_schur:
        determinant = (D0*D1).hi
        u,e,b,_,_ = I0
        if quartic_tangent(Gd-u*(R-T*x)/(T*y),u*R/(D0*T*y),
                            (e**4*b*b/(D0*(T*y)**2)).hi,determinant,t):
            return "diagonal pointwise Schur"
        u,e,b,_,_ = I1
        if quartic_tangent(G2+u*rho*v/T,-u*rho*v/(T*D1),
                            (e**4*b*b*(rho/T)**2/D1).hi,determinant,t):
            return "second-ray pointwise Schur"
    return None


def check_algebra():
    import sympy as sp
    R,P,s = sp.symbols("R P s", positive=True)
    c = (R+P-1)/2
    M = 1+c
    left = -M/(1+s)-sp.log(1+s)
    assert sp.cancel(sp.diff(left,s)-(c-s)/(1+s)**2)==0
    ex = lambda x:x-sp.log(1+x)
    assert sp.simplify(left.subs(s,c)-left.subs(s,0)-ex(c))==0
    # The other half of the envelope has the same primitive with P in place of 1.
    right = -M/(P+s)-sp.log(P+s)
    assert sp.cancel(sp.diff(right,s)-(R-c-s)/(P+s)**2)==0
    assert sp.simplify(right.subs(s,R-c)-right.subs(s,0)-ex((R-c)/P))==0

    h,k,T,x,y,rho,v = sp.symbols("h k T x y rho v", positive=True)
    D0=R**2/P**2
    t=R*(R-T*x-T*y*k)/P**2
    assert sp.cancel((R-T*x-R*t/D0)/(T*y)-k)==0
    assert sp.cancel(h*(1+T*(rho*v/T)*(t/h-1)/(rho*v))-t)==0
    print("Centered transport weights and both common Gram shear identities verified.")


def check_joint_box():
    # Each row can be satisfied by a positive definite matrix on its own:
    # t=0 for the first row and t=1/2 for the second.
    D=Box(1)
    rows=((Box(1),Box(0),Q(1)),(Box(Q(3,4)),Box(Q(3,4)),Q(1)))
    for row in rows:
        assert common_gram(D,D,(row,)) is not None
    assert common_gram(D,D,rows) is None
    print("Individual dual norm feasibility can fail with a shared off-diagonal entry.")


def check_middle_terminal_box():
    """A constrained slice of the middle band near its right endpoint."""
    t,w = Box(".78559199",".78559201"),Box(".69518399",".69518401")
    R,x,y = t/(1-t),2*w/(1+w*w),(1-w*w)/(1+w*w)
    result = terminal_box(Box(".8739999",".874"),R,x,y,Box(".438803",".438806"),
                          Box(".8959",".8965"),Box(".90",".94"),Box("1.24998","1.25002"),
                          Box(".909885",".909891"),Box(".7855924",".7855936"),
                          Box("4.663984","4.663987"),Box("1.07367","1.07369"),
                          Box(".0000008",".0000012"))
    assert result == "second-ray centered transport"
    print("Shared terminal transport excludes a rational slice near q=0.438805.")


def check_dual_and_pointwise_boxes():
    cases = (
        (".0000001",
         (".874", ".785592", ".695184", ".438804", ".87916224625",
          ".94620150870", "1.27674718494", ".92468009832", ".78560086208",
          "4.65486209140", "1.10866058848", ".00000544937"),
         {"pointwise_schur": True}, "second-ray pointwise Schur"),
        (".00001",
         (".874", ".765", ".67", ".41", ".87943340288", ".74723233823",
          ".87367584246", ".93675632938", ".76533134884", "4.23545191639",
          "1.27045501967", ".00078416331"),
         {"dual_chord": True}, "common dual metric"),
    )
    for radius, values, options, expected in cases:
        radius = Q(radius)
        a,t,w,q,T,rho,v,m,A,P,pi,eps = [Box(Q(x)-radius,Q(x)+radius) for x in values]
        a = Box(a.lo,min(a.hi,Q(".874")))
        R,x,y = t/(1-t),2*w/(1+w*w),(1-w*w)/(1+w*w)
        args = (a,R,x,y,q,T,rho,v,m,A,P,pi,eps)
        assert terminal_box(*args) is None
        assert terminal_box(*args,**options) == expected
        print(f"New terminal exclusion near q={values[3]}: {expected}.")


def check_symmetric_trials():
    R,P,A = Box(3),Box(4),Box(Q(3,4))
    assert symmetric_trial_cap(R,P,A,omega(R)) < 3
    print("Symmetric Dikin trials certify B<3 for a saturated chord with P=4.")


def check_terminal_radius_boxes():
    previous = {"pointwise_schur": True, "dual_chord": True}
    cases = (
        ((".874", ".785592", ".695184", ".438804", ".97399609572",
          ".81082705876", "1.12295562619", "1.03549136835", ".78560111892",
          "4.65936377778", "1.51298922951", ".00000546685"),
         {"schur_profile": True}, "second-ray terminal radius band"),
        ((".874", ".785592", ".695184", ".438804", ".86037970859",
          ".86407177635", ".81472271285", ".80766686334", ".78560326567",
          "4.65893660057", ".69079577556", ".00000319964"),
         {"dikin_radii": True}, "diagonal terminal radius band"),
    )
    for values,option,expected in cases:
        def interval(value, index):
            radius = Q(".00000001") if index in (3,11) else Q(".000001")
            return Box(Q(value)-radius,Q(value)+radius)

        a,t,w,q,T,rho,v,m,A,P,pi,eps = [interval(x,j) for j,x in enumerate(values)]
        a = Box(a.lo,Q(".874"))
        R,x,y = t/(1-t),2*w/(1+w*w),(1-w*w)/(1+w*w)
        args = (a,R,x,y,q,T,rho,v,m,A,P,pi,eps)
        assert terminal_box(*args,**previous) is None
        if "dikin_radii" in option:
            assert terminal_box(*args,schur_profile=True,**previous) is None
        assert terminal_box(*args,**previous,**option) == expected
        print(f"Coupled terminal state excluded by {next(iter(option))}.")


if __name__=="__main__":
    check_algebra()
    check_joint_box()
    check_middle_terminal_box()
    check_dual_and_pointwise_boxes()
    check_symmetric_trials()
    check_terminal_radius_boxes()

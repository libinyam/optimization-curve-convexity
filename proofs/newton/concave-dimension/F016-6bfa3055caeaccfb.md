# Verified proof

Project: `newton-concave-dimension`
Fact: F016
Fact id: `6bfa3055caeaccfb`
Title: Nonadjacent activity obstruction for three-step axis-aligned Newton staircases
Status: verified
Verifier: independent-codex
Verdict: correct
Verification run: 20261212T124213Z_5fd1747b80ce
Predecessors in this project: F011, F002
Revalidation label: independent-verifier-only
Controller full-proof revalidation: not part of this project's passing completion chain. Accepted by the independent verifier only. `formal_certificate: false` for the project completion.

<!-- hyprover:body -->
Write d_i=x_{i+1}-x_i. For the last interior Hessian H_2, the jet identity g_2^Td_1=0 and g_2=-H_2d_2 give d_1^TH_2d_2=0. Set A_2=d_2^TH_2d_2>0 and C_2=d_1^TH_2d_1>0. Completing the square for q_2 gives
q_2(x)=v_2-A_2/2+(1/2)(x-x_3)^TH_2(x-x_3).
Activity at index 3 says q_2(x_3)<q_3(x_3)=v_3. Since q_2(x_3)=v_2-A_2/2 and v_3=v_2-delta_2, this yields A_2>2 delta_2.

At index 0, the defining activity inequality is q_0(x_0)>q_2(x_0). By definition q_0(x_0)=v_0; this equality does not require g_0=0. Hence q_2(x_0)<v_0. Substituting the completed-square expression gives
v_2-A_2/2+(1/2)(x_0-x_3)^TH_2(x_0-x_3)<v_0,
and therefore
(x_0-x_3)^TH_2(x_0-x_3)<A_2+2(v_0-v_2)=A_2+2(delta_0+delta_1).
Now x_0-x_3=-(s_0+s_2)e_1-s_1e_2, while d_2=s_2e_1 and d_1=s_1e_2 are H_2-orthogonal. Thus
(x_0-x_3)^TH_2(x_0-x_3)=C_2+A_2((s_0+s_2)/s_2)^2.
Substitution and cancellation of A_2 give
C_2+A_2(2*s_0/s_2+(s_0/s_2)^2)<2(delta_0+delta_1).
Since C_2>0 and A_2>2 delta_2, the asserted necessary inequality follows. If delta_0<delta_1<delta_2, then delta_0+delta_1<2 delta_2, so the necessary inequality forces 2*s_0/s_2+(s_0/s_2)^2<2. For r=s_0/s_2>0 this is equivalent to r^2+2r-2<0, hence r<sqrt(3)-1. Taking s_0=s_2 gives r=1 and a contradiction.
<!-- hyprover:end-body -->

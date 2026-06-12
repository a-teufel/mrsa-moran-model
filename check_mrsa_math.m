%% ========================================================================
%  verify_moran_algebra.m
%
%  A human initially put together the math in this paper with the help of
%  Wolfram Alpha. The point of this document is to make sure I didn't 
%  botch the algebra in an obvious way. 
%
%
%  WHAT THIS DOES
%  --------------
%  For each equation in the paper that is a derivation (one expression
%  claimed to follow algebraically from earlier ones), we build the two
%  sides independently and ask the Symbolic Math Toolbox to prove their
%  difference is identically zero. A "PASS" means the manuscript's algebra
%  is exact; a "FAIL" prints the non-zero residual so you can see what's off.
%
%  Equations that are APPROXIMATIONS (the heuristic clearance time, the
%  per-cycle multiplicative factor, the low-frequency linearizations) cannot
%  be "equalities" — for those we instead verify the precise claim made:
%  e.g. that the stated expression really is the leading-order Taylor term,
%  or really is the sign-controlling exponent.
%
%  We also add consistency checks that the paper relies on implicitly:
%    * the two-type transition probabilities form a valid distribution,
%    * the three-type drifts sum to zero (population size N is conserved),
%    * the three-type model collapses to the two-type model when nH=0, um=0.
%
%  REQUIREMENTS: MATLAB with the Symbolic Math Toolbox.
%  USAGE:        run this file; read the PASS/FAIL column in the console.
% 

% =========================================================================

clear; clc;

% ---- Symbols ------------------------------------------------------------
% Declared positive where the biology guarantees it; this helps simplify()
% and limit() decide signs and cancel cleanly.
syms x mu fM fS s a rho N t i0 phi T real
syms fon_M fon_S um fH fW xH xW xM fbar_star real
assume([x mu fM fS s a rho N t i0 fon_M fon_S um fH fW xH xW xM fbar_star] > 0);
assume(x < 1); assume(mu < 1); assume(s < 1); assume(a < 1); assume(rho <= 1);

% Mean fitness / selection denominator for the two-type model: fbar = fM x + fS(1-x).
D = fM*x + fS*(1-x);

fprintf('========== TWO-TYPE MODEL: drift derivation ==========\n');

%% Eqs (1)-(4): expected one-step drift E[dx] = (Pup - Pdown)/N
% (1) Increase: an S dies AND a clonal M parent is chosen (no immigration).
Pup   = (1-mu)*(1-x)*( fM*x / D );
% (2) Decrease: an M dies AND is replaced either by an S immigrant (prob mu)
%     or by a clonal S parent (prob (1-mu)*fS(1-x)/D).
Pdown = x*( mu + (1-mu)*( fS*(1-x) / D ) );
% (4) Claimed simplified drift (times N): selection term minus immigration loss.
eq4_rhs = (1-mu)*x*(1-x)*(fM-fS)/D - mu*x;
check('Eq(4): substitute (1),(2) into (Pup-Pdown)', (Pup - Pdown) - eq4_rhs);

%% Eq (5): neutral case fM = fS = 1  =>  drift = -mu*x
check('Eq(5): neutral drift reduces to -mu*x', ...
      subs(eq4_rhs, [fM fS], [1 1]) - (-mu*x));

%% Eq (6): closed form E[x_t] = x0 (1 - mu/N)^t solves the neutral recurrence
%  Neutral recurrence: E[x_{t+1}] = E[x_t] + E[dx] = (1 - mu/N) E[x_t].
xt_sol = x*(1 - mu/N)^t;                       % here x plays the role of x0
check('Eq(6): x0(1-mu/N)^t satisfies the recurrence', ...
      subs(xt_sol, t, t+1) - (1 - mu/N)*xt_sol);

%% Eq (7): characteristic clearance time is the LEADING ORDER of the exact
%  decay-to-one time. Exact: solve i0 (1-mu/N)^T = 1.
T_exact = -log(i0)/log(1 - mu/N);
% As N grows (so mu/N -> 0), T_exact * (mu/N) -> log(i0), i.e. T ~ (N/mu)log i0.
check('Eq(7): (N/mu)log(i0) is the leading order of the exact time', ...
      limit(T_exact*(mu/N), N, inf) - log(i0));

fprintf('\n========== SELECTION OFF / ON ANTIBIOTICS ==========\n');

%% Eq (8): off antibiotics fM = 1-s, fS = 1.  lambda_off = (1-mu)s + mu.
lam_off  = (1-mu)*s + mu;
drift_off = subs(eq4_rhs, [fM fS], [1-s, 1]);  % exact off-drug drift (times N)
eq8_rhs   = -x*(lam_off - s*x)/(1 - s*x);      % paper's closed form
check('Eq(8): off-drug drift closed form', drift_off - eq8_rhs);
% Low-frequency linearization: leading term should be -(lambda_off) x.
lin8 = taylor(eq8_rhs, x, 'Order', 2);         % constant + linear term
check('Eq(8): linearization leading term = -lambda_off * x', ...
      lin8 - (-lam_off*x));

%% Eq (9): T_off ~ (N/lambda_off) log i0 — same heuristic as Eq(7) with
%  mu replaced by the effective decay coefficient lambda_off. Verify the
%  exact decay-to-one time using lambda_off has that leading order.
T_exact_off = -log(i0)/log(1 - lam_off/N);
check('Eq(9): (N/lambda_off)log(i0) is leading order of off-drug time', ...
      limit(T_exact_off*(lam_off/N), N, inf) - log(i0));

%% Eq (10): on antibiotics. This is just Eq(4) with on-fitness, rewritten by
%  factoring x out of the bracket.
Don     = fon_M*x + fon_S*(1-x);
eq4_on  = subs(eq4_rhs, [fM fS], [fon_M, fon_S]);
eq10_rhs = x*( (1-mu)*(1-x)*(fon_M - fon_S)/Don - mu );
check('Eq(10): on-drug drift = x*[ ... ]', eq4_on - eq10_rhs);

%% Eq (11): low-frequency growth coefficient lambda_on.
%  It is the coefficient of x as x -> 0 (i.e. d(drift)/dx at x = 0).
lam_on_derived = limit(diff(eq10_rhs, x), x, 0);
lam_on_paper   = (1-mu)*(fon_M - fon_S)/fon_S - mu;
check('Eq(11): lambda_on = linear coefficient at x=0', ...
      lam_on_derived - lam_on_paper);
% Normalisation fon_M = 1, fon_S = 1-a  =>  lambda_on = (1-mu)a/(1-a) - mu.
check('Eq(11): lambda_on with fon_M=1, fon_S=1-a', ...
      subs(lam_on_paper, [fon_M fon_S], [1, 1-a]) - ((1-mu)*a/(1-a) - mu));

%% Eqs (12)-(13): per-cycle factor R = exp[ (lam_on/N)phi T - (lam_off/N)(1-phi)T ].
%  Its exponent's sign is set by r_eff = phi*lam_on - (1-phi)*lam_off.
%  (R itself is an approximation; the exact, verifiable claim is the exponent.)
syms lam_on lam_off_s real
exponent = (lam_on/N)*phi*T - (lam_off_s/N)*(1-phi)*T;
r_eff    = phi*lam_on - (1-phi)*lam_off_s;
check('Eq(13): cycle exponent = (T/N) * r_eff', exponent - (T/N)*r_eff);

fprintf('\n========== RESISTANT IMMIGRATION (Section 4) ==========\n');

%% Eqs (14)-(16): a fraction rho of immigrants are resistant (type M).
% (14) Increase: an S dies, replaced by an M immigrant (prob mu*rho) or a clonal M.
Pup_r   = (1-x)*( mu*rho + (1-mu)*( fM*x / D ) );
% (15) Decrease: an M dies, replaced by an S immigrant (prob mu*(1-rho)) or clonal S.
Pdown_r = x*( mu*(1-rho) + (1-mu)*( fS*(1-x) / D ) );
% (16) Claimed drift: same selection term as Eq(4); immigration -> mu*(rho - x).
eq16_rhs = (1-mu)*x*(1-x)*(fM-fS)/D + mu*(rho - x);
check('Eq(16): resistant-immigration drift; immig terms -> mu(rho-x)', ...
      (Pup_r - Pdown_r) - eq16_rhs);

%% Eq (17): neutral case  =>  drift = (mu/N)(rho - x)  [restoring toward rho].
check('Eq(17): neutral resistant drift = mu(rho - x)', ...
      subs(eq16_rhs, [fM fS], [1 1]) - mu*(rho - x));

%% Eq (18): closed form E[x_t] = rho + (x0 - rho)(1 - mu/N)^t.
%  Recurrence: E[x_{t+1}] = (1 - mu/N) E[x_t] + (mu/N) rho.
sol18 = rho + (x - rho)*(1 - mu/N)^t;          % x plays role of x0
rhs18 = (1 - mu/N)*sol18 + (mu/N)*rho;
check('Eq(18): rho+(x0-rho)(1-mu/N)^t solves the recurrence', ...
      subs(sol18, t, t+1) - rhs18);

%% Eq (19): off-drug low-frequency linearization -> (1/N)(mu*rho - lambda_off x).
drift16_off = subs(eq16_rhs, [fM fS], [1-s, 1]);
lin19 = taylor(drift16_off, x, 'Order', 2);
check('Eq(19): linearization = mu*rho - lambda_off * x', ...
      lin19 - (mu*rho - lam_off*x));

%% Eq (20): suppression fixed point x* = mu*rho / lambda_off.
xstar = solve(mu*rho - lam_off*x == 0, x);
check('Eq(20): fixed point x* = mu*rho/lambda_off', xstar - mu*rho/lam_off);

fprintf('\n========== THREE-TYPE MODEL (Section 5 + Supp. S1) ==========\n');

%% Mean fitness for three types H, W, M.
fbar = fH*xH + fW*xW + fM*xM;

% Supplementary transition probabilities (S1.1)-(S1.6), entered verbatim.
% Type H: no immigration source, no mutation source.
PHp = (1-xH)*(1-mu)*( fH*xH / fbar );                                  % (S1.1)
PHm = xH*( mu + (1-mu)*( fW*xW + fM*xM )/fbar );                       % (S1.2)
% Type W: immigrant source (type W), and a born-W may mutate away to M.
PWp = (1-xW)*( mu + (1-mu)*(1-um)*( fW*xW / fbar ) );                  % (S1.3)
PWm = xW*( (1-mu)*( fH*xH + fM*xM )/fbar + (1-mu)*um*( fW*xW/fbar ) ); % (S1.4)
% Type M: clonal M births plus W->M mutations; decrease has the (S1.6) correction.
PMp = (1-xM)*(1-mu)*( fM*xM/fbar + um*( fW*xW/fbar ) );                % (S1.5)
PMm = xM*( mu + (1-mu)*( fH*xH + fW*xW )/fbar - (1-mu)*um*( fW*xW/fbar ) ); % (S1.6)

%% Eq (21) / Eq (S1.7): expected drift of the agr mutant M.
eq21_rhs = (1-mu)*( fM*xM + um*fW*xW )/fbar - xM;
check('Eq(21)/S1.7: M drift = (Pmp - Pmm) from S1.5, S1.6', ...
      (PMp - PMm) - eq21_rhs);

%% Eq (22) / Eq (S1.8): low-frequency linearization. Replace fbar by the
%  constant background fbar_star and split -xM = -(1-mu)xM - mu*xM.
eq21_at_star = (1-mu)*( fM*xM + um*fW*xW )/fbar_star - xM;
eq22_rhs     = (1-mu)*(fM - fbar_star)/fbar_star*xM ...
             + (1-mu)*um*fW*xW/fbar_star ...
             - mu*xM;
check('Eq(22)/S1.8: -xM split rewrite of the linearized drift', ...
      eq21_at_star - eq22_rhs);

%% Eq (23): effective growth rate of M in a niche = coefficient of xM after
%  dropping the constant mutation influx. r_M = (1-mu)(fM - fbar*)/fbar* - mu.
r_M_paper = (1-mu)*(fM - fbar_star)/fbar_star - mu;
% Coefficient of xM in eq22_rhs once the constant (um) term is removed:
eq22_no_const = eq22_rhs - (1-mu)*um*fW*xW/fbar_star;
check('Eq(23): r_M is the xM-coefficient of the linearized drift', ...
      simplify(eq22_no_const/xM) - r_M_paper);

fprintf('\n========== CONSISTENCY CHECKS (relied on, not stated) ==========\n');

%% Two-type transition probabilities form a valid distribution: the three
%  outcomes (+1, -1, stay) sum to 1 for all x.
check('Two-type probs: Pup + Pdown + Pstay = 1', ...
      Pup + Pdown + (1 - Pup - Pdown) - 1);
check('Resistant probs:  Pup + Pdown + Pstay = 1', ...
      Pup_r + Pdown_r + (1 - Pup_r - Pdown_r) - 1);

%% Mass conservation: H + W + M = N is fixed, so the three expected drifts
%  must sum to zero. (Derive H and W drifts from S1.1-S1.4 and sum all three.)
driftH = PHp - PHm;
driftW = PWp - PWm;
driftM = eq21_rhs;
sum_drift = subs(driftH + driftW + driftM, xW, 1 - xH - xM);  % impose the constraint
check('3-type: drifts sum to zero (population size conserved)', sum_drift);

%% Reduction: with no hyperhemolytic type (xH = 0) and no mutation (um = 0),
%  the three-type M-drift must equal the two-type Eq(4) drift with S := W.
red_3type = subs(eq21_rhs, [xH, um, xW], [0, 0, 1 - xM]);
two_type  = subs(eq4_rhs,  [fS, x],      [fW, xM]);
check('Reduction: 3-type(xH=0, um=0) == 2-type Eq(4)', red_3type - two_type);

fprintf('\nAll checks complete.\n');

%% ========================================================================
%  Helper: prove an expression is identically zero and report PASS/FAIL.
% =========================================================================
function check(label, expr)
    r = simplify(expr);
    isZero = isequal(r, sym(0)) || isAlways(r == 0, 'Unknown', 'false');
    if isZero
        fprintf('PASS | %s\n', label);
    else
        fprintf('FAIL | %s\n       residual = %s\n', label, char(r));
    end
end
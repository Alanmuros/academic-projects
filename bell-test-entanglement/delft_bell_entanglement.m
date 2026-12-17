%% ============================================================
%  What can the published numbers of a loophole-free Bell test tell us
%  about how much entanglement the state has, and under which assumptions?
% ============================================================
% Data: B. Hensen et al., Nature 526, 682 (2015) ("Delft experiment").
%
% HOW THE FILE IS ORGANISED
%   1  entanglement measures: EF (formation), ER (relative entropy)
%   2  test states and self-tests of the tools
%   M0 Delft model state, its correlations and its CHSH value
%   M1 Fig. 4a: S, its uncertainty and the p-values from the raw counts
%   M2 Fig. 3c: raw correlations and the fidelity bound
%   M3 model state: is it Bell-diagonal? how entangled? does it explain
%      the Bell data?
%   M4 Werner map (Fig. 1): entanglement versus CHSH violation
%   M5 random states (Ginibre) and Figure 2: do the bounds hold for ANY
%      two-qubit state?
%   M6 assumption ladder: what the data say under increasingly strong
%      assumptions, and the conclusions
%   Local functions (MATLAB needs them at the end of a script)
%
% CONVENTIONS USED EVERYWHERE
%   - up = |0>, down = |1>. Two-qubit order |00>,|01>,|10>,|11> =
%     |uu>,|ud>,|du>,|dd>. First qubit = box A, second qubit = box B.
%   - Entropies and entanglement are in bits (log2): 1 ebit is the
%     entanglement of one singlet.
%   - F is always the fidelity with the singlet, F = <singlet|rho|singlet>.
%   - Angles are in radians. A spin measured "along angle th" means the
%     +-1 observable cos(th)*sigma_z + sin(th)*sigma_x (x-z plane).
%   - Every test prints [ ok ] or stops with an error, so a clean run means
%     all the tools reproduce the known values.
%
% USE OF AI
% All the ideas, the research question, the structure of the project
% (modules M0-M6) and the analysis were conceived and written by the team.
% The modules were designed to make sure we understand every concept and
% the context of the experiment. Only M6 (the assumption ladder) gives new
% results beyond those already in the paper; M5 is our own numerical test
% of the bounds used there.
% Claude (Anthropic) was used only as a writing and coding assistant, to:
%   - reorder the code and the ideas in it;
%   - improve vocabulary and grammar in the comments;
%   - correct mistaken concepts in our explanations;
%   - brainstorm implementation details: which functions to use for a task,
%     how to make the plots clearer, and how to write the fprintf messages.
% We checked every suggestion and take responsibility for the final code.
%

clear; close all; clc; format long
set(groot, 'defaultFigureColor', 'w')   % white figures
rng(1)                                  % reproducible random numbers

[sx, sy, sz] = pauliMatrices();         % Pauli matrices (defined at the end)

%% 1. ENTANGLEMENT MEASURES
%
% Goal: one number saying how entangled a two-qubit state rho is, in ebits.
% We build two measures; both are zero for separable states.
%   EF  entanglement of formation (Bennett et al. 1996, Wootters 1998).
%       Vedral et al. 1997 call the same quantity "entanglement of
%       creation". Idea: the cost, in singlets, of creating rho. For two
%       qubits it has a closed form through the concurrence C.
%   ER  relative entropy of entanglement (Vedral et al. 1997). Idea: the
%       "distance" from rho to the closest separable state. We only have a
%       closed form for Bell-diagonal states (Werner states are one case),
%       as a function of the fidelity F.
% Each one is defined, with its derivation, where it appears below.

%% STATES AND BASIS
%
% A qubit is a two-level system (spin-1/2: up/down; photon: H/V). With
% up = 0 and down = 1, the two-qubit basis is
%   {|00>, |01>, |10>, |11>} = {|up up>, |up down>, |down up>, |down down>}
% (the order used by Wootters). A state of two qubits is a 4x4 density
% matrix rho: Hermitian, positive semidefinite, trace 1.
% A pure state is ENTANGLED if it does not factorize, i.e. if each qubit
% has no pure state of its own. A mixed state is entangled if it cannot be
% written as a mixture of factorizable (product) pure states.
% The classic example is the singlet,
%   |singlet> = ( |up down> - |down up> ) / sqrt(2),
% in which neither particle has a definite spin direction of its own.

singlet = [0, 1, -1, 0]'/sqrt(2);

%% WERNER STATES
%
% Fidelity: for a pure target |phi>, F = <phi|rho|phi> is the probability
% that rho passes the test "are you |phi>?" (F = 1 only if
% rho = |phi><phi|). Here the target is the singlet.
%
% A Werner state is the singlet mixed with white noise: weight F on the
% singlet and (1-F)/3 on each of the other three Bell states,
%   rho(F) = F|singlet><singlet| + (1-F)/3 * (other three Bell projectors).
% The four Bell projectors add up to the identity, so "the other three" is
% eye(4) - |singlet><singlet|.
% Facts used later:
%   - trace = F + (1-F) = 1; eigenvalues F and (1-F)/3 (three times);
%   - entangled exactly when F > 1/2 (F runs from 1/4, the maximally
%     mixed state, to 1);
%   - invariant when the same unitary acts on both qubits, and a special
%     case of Bell-diagonal states;
%   - the spin flip (see concurrence) leaves it unchanged: rho~ = rho.

werner = @(F) F*(singlet*singlet') + (1-F)/3*(eye(4) - singlet*singlet');

%% RANDOM STATES (Ginibre recipe)
%
% A valid rho must be Hermitian, positive semidefinite and have trace 1; a
% matrix filled with random numbers fails the first two. For any matrix
% G, G*G' is Hermitian and positive (<v|GG'|v> = |G'v|^2 >= 0), and
% dividing by the trace fixes the normalisation. The 16 entries of G can be
% read as the components of a random pure state of two 4-level systems;
% G*G' is the state left after discarding one of them. A square G gives the
% Hilbert-Schmidt ensemble; randn(4,K) with K = 1, 2 gives pure / rank-2
% states.
% Use: test the formulas on states that are NOT Werner states (Smolin did
% the same for Wootters' formula, on thousands of random density matrices;
% Wootters, p. 5).

ginibre = randn(4) + 1i*randn(4);
rhoRandom = ginibre*ginibre';
rhoRandom = rhoRandom/trace(rhoRandom);

%% RELATIVE ENTROPY OF ENTANGLEMENT (ER)
%
% Idea: entanglement = distance from the state sigma to the closest
% separable state rho, measured with the relative entropy
%   S(sigma||rho) = tr[ sigma (ln sigma - ln rho) ],
%   E_R(sigma) = minimum of S(sigma||rho) over all separable rho.
% Why it makes sense: the closest separable state captures the classical
% correlations of sigma, so what is left is quantum correlation.
% For a Bell-diagonal state whose largest eigenvalue is F >= 1/2, the
% minimisation can be done exactly (Prop. 2 of Vedral et al.):
%   E_R = ln2 + F ln F + (1-F) ln(1-F)   [nats]  =  1 - h2(F)   [bits].
% For F <= 1/2 the state is separable and E_R = 0; max(F,0.5) puts both
% cases in one formula (at F = 0.5, 1 - h2(0.5) = 0).
% LIMIT: F must be the LARGEST eigenvalue of a Bell-diagonal state. This is
% not a general formula (it needs a minimisation over separable states).

ER = @(F) 1 - h2(max(F, 0.5));

%% ENTANGLEMENT OF FORMATION (EF)
%
% (Wootters, "Entanglement of Formation of an Arbitrary State of Two Qubits")
% Step 1 - pure states. The entanglement of a pure state is the entropy of
% either half:  E(psi) = -tr(rho_A log2 rho_A) = -tr(rho_B log2 rho_B).
% Justification: many pairs in state |psi> can be converted into singlets
% (and back) at an asymptotic rate of E(psi) singlets per pair.
% Step 2 - mixed states. rho can be written as a mixture of pure states in
% many ways, rho = sum_i p_i |psi_i><psi_i|. The entanglement of formation
% is the smallest average entanglement over all such decompositions,
%   E_F(rho) = min sum_i p_i E(psi_i),
% i.e. the cheapest ensemble of pure states that makes rho. It is meant to
% quantify the resources needed to create rho. (Reading it as an exact
% asymptotic cost per copy needs E_F to be additive; Wootters notes this
% was unproven in 1997 - check later literature before claiming it.)
% Step 3 - two qubits. The minimisation has a closed form:
%   E_F(rho) = EF(C(rho)),   EF(C) = h2( (1 + sqrt(1 - C^2)) / 2 ),
% where C is the concurrence (function at the end of this file).
% Why this formula: a pure state with Schmidt weights a and 1-a has
% C = 2 sqrt(a(1-a)); then (1 +- sqrt(1-C^2))/2 are exactly the two
% eigenvalues a and 1-a of rho_A, and EF(C) is their binary entropy.
% EF(C) rises monotonically from 0 (C = 0, product state) to 1 ebit (C = 1,
% singlet) and is convex, so C itself can be used as a measure.
% max(min(1,C),0) clips C to [0,1] against rounding errors.

EF = @(C) h2((1 + sqrt(1 - max(min(1, C), 0).^2))/2);

%% 2. SELF-TESTS
%
% Each test compares the code with a result known independently (see
% "check" at the end). Concurrence tests use tolerance 1e-6, not 1e-10: for
% pure states the square roots of rounding noise give errors near 1e-8.

% Binary entropy: 1 bit at p = 0.5, 0 at p = 0 or 1 (about 4e-11 here
% because of the clamp inside h2).
check('h2(0.5)  maximum uncertainty', h2(0.5),  1,   1e-9);
check('h2(0.11) about one half',      h2(0.11), 0.5, 1e-3);
check('h2(0)    clamped, near zero',  h2(0),    0,   1e-9);

% Vedral et al. ("Quantifying Entanglement"): Werner state with F = 0.625
% has E_R = 0.04 and E_F = 0.117 bits. For a Werner state C = 2F-1, so
% F = 0.625 means C = 0.25.
check('ER(0.625)  (Vedral et al.: 0.04)', ER(0.625), 0.0456, 1e-4);
check('EF(C=0.25) (Vedral et al.: 0.117)', EF(0.25), 0.1176, 1e-4);

% Below threshold both measures vanish. EF(-0.2) only tests the clipping
% of C to [0,1]; ER(0.4) is a separable Werner state (F < 1/2).
check('EF clipping (C = -0.2)',      EF(-0.2), 0, 1e-9);
check('ER of separable (F = 0.4)',   ER(0.4),  0, 1e-9);

% Werner state at F = 0.9: trace 1 (as every density matrix) and
% eigenvalues 0.9 and (1-F)/3 = 1/30 (three times).
check('trace of Werner(0.9)',       trace(werner(0.9)), 1, 1e-12);
check('eigenvalues of Werner(0.9)', sort(eig(werner(0.9))), [1/30; 1/30; 1/30; 0.9], 1e-12);

% Concurrence (Wootters, p. 4): the singlet is unchanged by the spin flip
% (up to a sign), so C = 1; a product state is mapped to an orthogonal
% state, so C = 0; a Werner state has C = 2F-1.
check('C(singlet) = 1',          concurrence(singlet*singlet'),  1,   1e-6);
check('C(|00>) = 0',             concurrence(diag([1 0 0 0])),   0,   1e-6);
check('C(Werner 0.9) = 2F-1',    concurrence(werner(0.9)),       0.8, 1e-6);

% A non-Werner pure state sqrt(0.8)|00> + sqrt(0.2)|11>. Here rho~ differs
% from rho, so this test exercises the whole formula (Y matrix and conj).
% For a|00> + b|11>, C = 2|ab| = 0.8 and E_F = h2(0.8) = 0.7219, the entropy
% of the reduced state with eigenvalues 0.8 and 0.2.
vecPure = [sqrt(0.8); 0; 0; sqrt(0.2)];
Cpure = concurrence(vecPure*vecPure');
check('C(pure state) = 2|ab|',   Cpure,     0.8,    1e-6);
check('EF(pure state) = h2(0.8)', EF(Cpure), 0.7219, 1e-4);

% The Ginibre recipe must give a valid state.
check('random state: Hermitian',           norm(rhoRandom - rhoRandom'),     0, 1e-12);
check('random state: min eigenvalue >= 0', min(0, min(eig(rhoRandom))),      0, 1e-12);
check('random state: trace = 1',           trace(rhoRandom),                 1, 1e-12);

%% M0. DELFT MODEL STATE, CORRELATIONS AND CHSH VALUE
%
% THE BELL (CHSH) TEST. Two boxes A and B receive random inputs a, b in
% {0,1} and return x, y = +-1. The correlation for inputs (a,b) is
% E(a,b) = <x*y>, and the CHSH value is
%   S = E(0,0) + E(0,1) + E(1,0) - E(1,1).
% Local realism requires |S| <= 2; quantum mechanics allows up to
% 2*sqrt(2) = 2.83 (Tsirelson bound).
%
% THE MODEL STATE. The paper models the heralded spin-spin state (before
% read-out errors) as, in the basis uu, ud, du, dd:
%       rho = 1/2 * [1-Fz   0    0    0  ;
%                     0     Fz  -V    0  ;
%                     0    -V    Fz   0  ;
%                     0     0    0   1-Fz]
%   Fz = probability that the two spins are anti-aligned (populations of
%        |ud> and |du>); the remaining 1-Fz sits in |uu> and |dd>.
%   V  = coherence between |ud> and |du> (the off-diagonal -V/2). V = 1
%        is a true superposition (|ud>-|du>)/sqrt(2); V = 0 is a classical
%        50/50 mixture. In the experiment V is limited mainly by how
%        indistinguishable the two photons are at the herald.
% Values (Supplementary Information, as in our notes): Fz = 0.967 and
% V = 0.873 +- 0.06, which give F = (Fz+V)/2 = 0.92 +- 0.03.
% A valid state needs V <= Fz, otherwise the eigenvalue (Fz-V)/2 < 0.

modelState = @(Fz, V) 0.5*[1-Fz, 0, 0, 0; 0, Fz, -V, 0; 0, -V, Fz, 0; 0, 0, 0, 1-Fz];

Fz = 0.967;
V  = 0.873;
assert(V <= Fz, 'Invalid model state: V must not exceed Fz.');
rhoModel = modelState(Fz, V);
Fmodel = real(singlet'*rhoModel*singlet);

check('model state: trace = 1',        trace(rhoModel), 1, 1e-12);
check('model state: eigenvalues',      sort(eig(rhoModel)), ...
      [(1-Fz)/2; (1-Fz)/2; (Fz-V)/2; (Fz+V)/2], 1e-12);
check('model state: F = (Fz+V)/2',     Fmodel, 0.92, 1e-12);

% CORRELATION MATRIX. For +-1 spin observables along unit vectors a (box A)
% and b (box B), E(a,b) = sum_ij a_i T_ij b_j with
%   T_ij = tr[ rho (sigma_i (x) sigma_j) ],  i,j in {x,y,z}.
% So the 3x3 matrix T holds ALL the correlations of the state. Examples:
% the singlet has T = -identity (E = -cos of the angle between a and b, as
% in the MIT notes); the model state has T = diag(-V, -V, 1-2*Fz).
Tmodel = corrMatrix(rhoModel);
check('T of the model state', Tmodel, diag([-V, -V, 1-2*Fz]), 1e-12);

% MAXIMUM CHSH VALUE (Horodecki criterion). With the best measurement
% angles and ideal detectors, a state reaches
%   S_max = 2*sqrt(m1 + m2),
% where m1 >= m2 >= m3 are the eigenvalues of T'*T. It tells how much
% violation the state could give. For the model state (|1-2Fz| >= V):
% S_max = 2*sqrt((2Fz-1)^2 + V^2) = 2.557 (the perfect singlet gives 2.83).
SmaxModel = smaxHorodecki(rhoModel);
check('S_max of the model state', SmaxModel, 2*sqrt((2*Fz-1)^2 + V^2), 1e-10);

% CHSH VALUE AT DELFT'S ANGLES. Box A measures at angles [0, pi/2] (Z and
% X); box B at [-3pi/4 - eps, 3pi/4 + eps] with eps = 0.026*pi (see
% delftAngles). Without eps, B's angles would be the optimum for a perfectly
% symmetric state; eps compensates that ZZ correlations are stronger than XX.
epsDelft = 0.026*pi;
[thA, thB]   = delftAngles(epsDelft);
[SdelftModel, EdelftModel] = chshAtAngles(rhoModel, thA, thB);
[thA0, thB0] = delftAngles(0);
[SzeroModel, EzeroModel]   = chshAtAngles(rhoModel, thA0, thB0);

fprintf('\nModel state, correlators E(0,0) E(0,1) E(1,0) E(1,1) and S:\n');
fprintf('  eps = 0.026*pi: %.3f %.3f %.3f %.3f | S = %.4f\n', reshape(EdelftModel.',1,[]), SdelftModel);
fprintf('  eps = 0       : %.3f %.3f %.3f %.3f | S = %.4f\n', reshape(EzeroModel.',1,[]),  SzeroModel);
check('S at Delft angles (eps = 0.026 pi)', SdelftModel, 2.5540, 1e-3);
check('S at eps = 0',                       SzeroModel,  2.5555, 1e-3);
assert(SdelftModel <= SmaxModel + 1e-12, 'S at given angles cannot exceed S_max.');

%% M1. FIG. 4a - THE BELL TEST: S, ITS UNCERTAINTY AND p-VALUES
%
% Fig. 4a gives, for each input pair (a,b), how many trials had x*y = +1
% (n+) and x*y = -1 (n-). Then
%   E(a,b) = (n+ - n-)/(n+ + n-)   estimates the correlation <x*y>,
%   S = E(0,0) + E(0,1) + E(1,0) - E(1,1).
% Local realism requires S <= 2; Delft found S = 2.42.

fig4a = [46 7; 63 16; 46 16; 10 41];     % rows: (a,b) = (0,0),(0,1),(1,0),(1,1)
nPlus   = fig4a(:,1);                    % trials with x*y = +1
nMinus  = fig4a(:,2);                    % trials with x*y = -1
nTrials = nPlus + nMinus;                % trials per input pair

Eexp = (nPlus - nMinus)./nTrials;        % 4x1 vector of correlators
Sexp = Eexp(1) + Eexp(2) + Eexp(3) - Eexp(4);

% UNCERTAINTY. Each E is an average of n values +-1 with mean E, so its
% variance is (1-E^2)/n. The four inputs use different trials, so the
% variances add and sigma is the square root of the sum.
sigmaS = sqrt(sum((1 - Eexp.^2)./nTrials));

fprintf('\nExperimental S = %.4f +- %.4f   (violation of S <= 2: %d)\n', Sexp, sigmaS, Sexp > 2);

% p-VALUE. Null hypothesis: some local-realist model produced the data. The
% p-value is the probability that such a model gives a violation at least
% this large by chance. A small p is evidence against local realism. It does
% NOT say how entangled the state is, nor how large the violation is.
%
% (1) "Conventional" analysis: independent trials and Gaussian errors.
%     z = (S-2)/sigma and p = one-sided Gaussian tail = 0.5*erfc(z/sqrt(2)).
zBell = (Sexp - 2)/sigmaS;
pGauss = 0.5*erfc(zBell/sqrt(2));

% (2) "Complete" analysis: arbitrary memory allowed. Call a trial a "win"
%     if x*y = +1 for inputs (0,0), (0,1), (1,0), or x*y = -1 for (1,1).
%     With random inputs, any local-realist model wins each trial with
%     probability at most 3/4, whatever happened before (so memory does not
%     help). Hence k wins in n trials is at most Binomial(n, 3/4), and
%     p = P(X >= k). betainc(0.75, k, n-k+1) is exactly that tail
%     (regularised incomplete beta function).
nTotal = sum(nTrials);                           % n = 245
kWins  = sum(nPlus(1:3)) + nMinus(4);            % k = 196
pBinom = betainc(0.75, kWins, nTotal - kWins + 1);

fprintf('Gaussian p-value = %.4f   | binomial p-value = %.4f   (k = %d of n = %d)\n', ...
        pGauss, pBinom, kWins, nTotal);
check('S from Fig. 4a counts',     Sexp,   2.4225, 5e-4);
check('sigma_S',                   sigmaS, 0.2038, 5e-4);
check('Gaussian p-value',          pGauss, 0.0191, 5e-4);
check('binomial p-value',          pBinom, 0.0391, 5e-4);

%% M2. FIG. 3c - RAW CORRELATIONS AND THE FIDELITY BOUND
%
% In the characterization runs both boxes measure along the SAME axis
% (collinear): ZZ and XX. Each measurement is along +Z or -Z (or +X or -X),
% chosen at random. For the singlet:
%   - same axis on both sides  -> outcomes always OPPOSITE (anti-correlated);
%   - one axis flipped (+Z on A, -Z on B) -> outcomes always EQUAL.
% Any deviation from this perfect pattern measures an imperfection: ZZ tests
% the populations, XX tests the coherence (a classical 50/50 mixture of ud
% and du passes ZZ but fails XX).
%
% DATA (Fig. 3c). Rows: panels +Z+Z/-Z-Z, +X+X/-X-X, +Z-Z/-Z+Z, +X-X/-X+X.
% Columns: outcomes uu, ud, du, dd (A first, B second).
counts3c = [1 14 17 2; 2 14 16 2; 19 1 1 25; 11 2 3 13];
nPanel = sum(counts3c, 2);                       % events per panel

% FAVOURABLE = what the singlet predicts: opposite (ud, du) for parallel
% axes (rows 1-2); equal (uu, dd) for flipped axes (rows 3-4).
nFav = zeros(4, 1);
nFav(1:2) = sum(counts3c(1:2, [2 3]), 2);
nFav(3:4) = sum(counts3c(3:4, [1 4]), 2);
fracFav = nFav./nPanel;
fprintf('\nPanel sizes:      %s\n', mat2str(nPanel'));
fprintf('Favourable counts: %s\n', mat2str(nFav'));
fprintf('Favourable fractions: %s\n', mat2str(round(fracFav', 3)));

% COMBINE panels per basis (Z: rows 1 and 3; X: rows 2 and 4).
%   fraction  = favourable events / events          (a probability)
%   contrast  = (favourable - unfavourable)/events = 2*fraction - 1
nZ = nPanel(1) + nPanel(3);
nX = nPanel(2) + nPanel(4);
fracZ = (nFav(1) + nFav(3))/nZ;
fracX = (nFav(2) + nFav(4))/nX;
contrastZ = 2*fracZ - 1;
contrastX = 2*fracX - 1;

% Each contrast is an average of n values +-1 with mean C, so
% sigma_C = sqrt((1-C^2)/n), as in M1.
sigmaContrastZ = sqrt((1 - contrastZ^2)/nZ);
sigmaContrastX = sqrt((1 - contrastX^2)/nX);
fprintf('ZZ contrast = %.3f +- %.3f   (n = %d)\n', contrastZ, sigmaContrastZ, nZ);
fprintf('XX contrast = %.3f +- %.3f   (n = %d)\n', contrastX, sigmaContrastX, nX);

% FIDELITY FROM THE RAW DATA. The singlet projector is
%   |singlet><singlet| = 1/4 (1 - XX - YY - ZZ)      (checked below),
% so F = 1/4 (1 - <XX> - <YY> - <ZZ>). Delft measured only ZZ and XX; we
% take <YY> = <XX> (no coherence between |uu> and |dd>, the same assumption
% as the model state). With <ZZ> = -contrastZ and <XX> = -contrastX:
%   F = (1 + contrastZ + 2*contrastX)/4 = (fracZ + contrastX)/2,
% the same form as the model's F = (Fz + V)/2 with Fz <-> fracZ, V <-> contrastX.
id2 = eye(2);
projectorPauli = 0.25*(kron(id2,id2) - kron(sx,sx) - kron(sy,sy) - kron(sz,sz));
check('singlet projector = 1/4(1-XX-YY-ZZ)', norm(singlet*singlet' - projectorPauli, 'fro'), 0, 1e-12);

Fdata = (1 + contrastZ + 2*contrastX)/4;
% Error propagation: dF/dcZ = 1/4 and dF/dcX = 1/2; the two datasets are
% independent, so sigma_F = sqrt(sigma_cZ^2 + 4 sigma_cX^2)/4.
sigmaFdata = sqrt(sigmaContrastZ^2 + 4*sigmaContrastX^2)/4;
fprintf('Fidelity from raw data: F = %.3f +- %.3f   (paper: 0.83 +- 0.05)\n', Fdata, sigmaFdata);
check('ZZ contrast',          contrastZ,  0.875,  1e-3);
check('XX contrast',          contrastX,  0.7143, 1e-3);
check('F from raw counts',    Fdata,      0.8259, 5e-4);
check('sigma_F',              sigmaFdata, 0.0461, 5e-4);

% MODEL VERSUS RAW. The raw numbers are lower than the model's: raw data
% include read-out errors and the errors of the microwave pulses that
% rotate the spin before an X read-out, so the gap is bigger for XX.
fprintf('\n--- Model vs raw ---\n');
fprintf('Fz: model = %.3f, raw = %.4f (difference %.4f)\n', Fz, fracZ, Fz - fracZ);
fprintf('V : model = %.3f, raw = %.3f  (difference %.3f)\n', V, contrastX, V - contrastX);

% FIGURE: reproduce Fig. 3c as a 2x2 grid of bar charts. Heights are the
% fractions N/n of each panel; error bars are the 1-sigma binomial error
% sqrt(p(1-p)/n) (the paper's error bars).
pOutcome = counts3c./nPanel;
errBar = sqrt(pOutcome.*(1 - pOutcome)./nPanel);
panelTitles = {'+Z+Z, -Z-Z', '+X+X, -X-X', '+Z-Z, -Z+Z', '+X-X, -X+X'};
outcomeLabels = {'\uparrow\uparrow', '\uparrow\downarrow', '\downarrow\uparrow', '\downarrow\downarrow'};

figure('Name', 'Fig. 3c reproduction', 'NumberTitle', 'off');
tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:4
    nexttile;
    bar(1:4, pOutcome(k,:), 0.6);
    hold on;
    errorbar(1:4, pOutcome(k,:), errBar(k,:), 'k.', 'LineWidth', 1.2, 'CapSize', 8);
    hold off;
    title(panelTitles{k});
    xticks(1:4);
    xticklabels(outcomeLabels);
    ylabel('N / n');
    ylim([0, 0.7]);
    grid on;
end
title(tl, 'Fig. 3c: outcomes of A and B with collinear axes');

%% M3. MODEL STATE: BELL-DIAGONAL? HOW ENTANGLED? DOES IT EXPLAIN THE DATA?
%
% STEP 1 - Is the model state Bell-diagonal? ER(F) is valid only for
% Bell-diagonal states, so we test it instead of assuming it. We express
% rho in the Bell basis: the columns of bellBasis are the four Bell states
% (|00>+|11>)/sqrt2, (|00>-|11>)/sqrt2, (|01>+|10>)/sqrt2, (|01>-|10>)/sqrt2.
% If rho is Bell-diagonal, rho in that basis is a diagonal matrix, and its
% diagonal entries are the weights on each Bell state (= eigenvalues).
bellBasis = (1/sqrt(2))*[1 1 0 0; 0 0 1 1; 0 0 1 -1; 1 -1 0 0];
rhoBell = bellBasis'*rhoModel*bellBasis;
offDiagNorm = norm(rhoBell - diag(diag(rhoBell)), 'fro');
fprintf('\nBell-basis off-diagonal norm = %.2e\n', offDiagNorm);
assert(offDiagNorm < 1e-12, 'Model state is not Bell-diagonal.');
assert(abs(Fmodel - max(eig(rhoModel))) < 1e-12, 'F must be the largest eigenvalue for ER(F).');

% STEP 2 - Entanglement of the model state. C from the numerical recipe;
% for a Bell-diagonal state C = 2F-1 = Fz+V-1. ER needs the fidelity F, EF
% the concurrence C.
Cmodel  = concurrence(rhoModel);
ERmodel = ER(Fmodel);
EFmodel = EF(Cmodel);
fprintf('Model state: C = %.4f, E_F = %.4f ebits, E_R = %.4f ebits\n', Cmodel, EFmodel, ERmodel);
check('C of the model state',   Cmodel,  Fz + V - 1, 1e-6);
check('E_F of the model state', EFmodel, 0.7758,     1e-3);
check('E_R of the model state', ERmodel, 0.5978,     1e-3);

% A Werner state with the same F has the SAME E_R and E_F, because for
% Bell-diagonal states both depend only on the largest eigenvalue F. They
% differ in CHSH: the model's correlation matrix is anisotropic (ZZ stronger
% than XX), so it can violate CHSH slightly more at equal entanglement.
rhoWerner = werner(Fmodel);
check('E_F: Werner(F) = model state', EF(concurrence(rhoWerner)), EFmodel, 1e-6);
fprintf('S_max at F = %.2f: model state %.4f vs Werner %.4f\n', Fmodel, SmaxModel, smaxHorodecki(rhoWerner));

% STEP 3 - Does model + read-out explain the measured correlators? Read-out
% errors shrink the correlations: a box that reads out correctly with
% probability f flips its +-1 outcome with probability 1-f, which multiplies
% its correlations by (2f-1). For both boxes (f = 0.971 and 0.963):
%   eta = (2*0.971-1)*(2*0.963-1) = 0.872.
% CRUDE: it treats the errors as symmetric; the real ones are asymmetric
% (bright vs dark state) and the paper uses the exact values from the
% Supplementary Information.
eta = (2*0.971 - 1)*(2*0.963 - 1);
Epred = eta*reshape(EdelftModel.', [], 1);       % model correlators, 4x1
Emeas = Eexp;                                    % measured correlators (M1)
sigmaE = sqrt((1 - Emeas.^2)./nTrials);
zScore = (Emeas - Epred)./sigmaE;

settings = ["(0,0)"; "(0,1)"; "(1,0)"; "(1,1)"];
comparison = table(settings, round(Epred,3), round(Emeas,3), round(zScore,1), ...
    'VariableNames', {'Setting', 'Predicted', 'Measured', 'z'});
disp(comparison);
SpredReadout = Epred(1) + Epred(2) + Epred(3) - Epred(4);
fprintf('S with read-out factor (crude) = %.2f | measured S = %.2f\n', SpredReadout, Sexp);

%% M4. WERNER MAP (FIG. 1): ENTANGLEMENT VERSUS CHSH VIOLATION
%
% The Werner family has ONE parameter (F), so entanglement and CHSH can be
% plotted against the same axis. For Werner states T = -p*identity with
% p = (4F-1)/3, so Horodecki's criterion gives S_max = 2*sqrt(2)*p:
smaxWerner = @(F) 2*sqrt(2)*(4*F - 1)/3;

% Check the analytic formula against the numerical criterion (this also
% tests werner, corrMatrix and smaxHorodecki together).
Fcheck = [0.625; 0.9; 1];
check('S_max(Werner): numeric vs analytic', ...
      arrayfun(@(f) smaxHorodecki(werner(f)), Fcheck), smaxWerner(Fcheck), 1e-9);
disp(table(Fcheck, ER(Fcheck), EF(2*Fcheck - 1), smaxWerner(Fcheck), ...
     'VariableNames', {'F', 'E_R', 'E_F', 'S_max'}));

% THRESHOLDS. Entanglement starts at F = 1/2. CHSH violation starts where
% S_max = 2, i.e. p = 1/sqrt(2), F = (1 + 3/sqrt(2))/4 = 0.7803. Between
% them the state is entangled but cannot violate CHSH.
Fent  = 0.5;
Fchsh = fzero(@(f) smaxWerner(f) - 2, 0.8);
check('CHSH threshold F', Fchsh, 0.7803, 1e-4);
fprintf('At the CHSH threshold: E_R = %.3f, E_F = %.3f ebits\n', ER(Fchsh), EF(2*Fchsh - 1));
check('concurrence at F = 0.50', concurrence(werner(0.50)), 0,    1e-6);
check('concurrence at F = 0.51', concurrence(werner(0.51)), 0.02, 1e-6);

% CURVES, and Delft's points: F from the raw data (a lower bound) and F
% from the model. The line S = 2.42 meets the Werner curve at the
% "Werner-equivalent" F (it assumes a Werner-like state and ignores
% read-out, so it underestimates the true F).
Fgrid = linspace(0.25, 1, 500);
ERcurve = ER(Fgrid);
EFcurve = EF(2*Fgrid - 1);
Scurve  = smaxWerner(Fgrid);
Fdelft  = [Fdata, Fmodel];
Fequiv  = (1 + 3*Sexp/(2*sqrt(2)))/4;
fprintf('Werner-equivalent F of the measured S: %.3f\n', Fequiv);

figure('Name', 'Werner states and the Delft experiment', 'NumberTitle', 'off');
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% Top panel: entanglement measures
ax1 = nexttile; hold(ax1, 'on');
fill(ax1, [Fent Fchsh Fchsh Fent], [0 0 1.05 1.05], [0.9 0.9 0.9], ...
     'EdgeColor', 'none', 'FaceAlpha', 0.5, 'HandleVisibility', 'off');
plot(ax1, Fgrid, ERcurve, 'LineWidth', 1.8, 'DisplayName', 'E_R(F)');
plot(ax1, Fgrid, EFcurve, 'LineWidth', 1.8, 'DisplayName', 'E_F(F)');
plot(ax1, Fdelft(1), ER(Fdelft(1)), 'ko', 'MarkerFaceColor', 'r', 'MarkerSize', 7, ...
     'DisplayName', sprintf('Delft data (F = %.3f)', Fdelft(1)));
plot(ax1, Fdelft(1), EF(2*Fdelft(1)-1), 'ko', 'MarkerFaceColor', 'r', 'MarkerSize', 7, 'HandleVisibility', 'off');
plot(ax1, Fdelft(2), ER(Fdelft(2)), 'ks', 'MarkerFaceColor', 'b', 'MarkerSize', 7, ...
     'DisplayName', sprintf('Delft model (F = %.2f)', Fdelft(2)));
plot(ax1, Fdelft(2), EF(2*Fdelft(2)-1), 'ks', 'MarkerFaceColor', 'b', 'MarkerSize', 7, 'HandleVisibility', 'off');
xline(ax1, Fent,  '--k', 'Entanglement (F = 0.5)', 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
xline(ax1, Fchsh, '--k', sprintf('CHSH (F = %.4f)', Fchsh), 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
ylabel(ax1, 'Entanglement (ebits)');
ylim(ax1, [0 1.05]); xlim(ax1, [0.25 1]);
legend(ax1, 'Location', 'northwest'); grid(ax1, 'on');

% Bottom panel: maximum CHSH value
ax2 = nexttile; hold(ax2, 'on');
fill(ax2, [Fent Fchsh Fchsh Fent], [0 0 3 3], [0.9 0.9 0.9], ...
     'EdgeColor', 'none', 'FaceAlpha', 0.5, 'HandleVisibility', 'off');
plot(ax2, Fgrid, Scurve, 'LineWidth', 1.8, 'Color', [0.49 0.18 0.56], 'DisplayName', 'S_{max}(F)');
plot(ax2, Fdelft(1), smaxWerner(Fdelft(1)), 'ko', 'MarkerFaceColor', 'r', 'MarkerSize', 7, ...
     'DisplayName', sprintf('Delft data (F = %.3f)', Fdelft(1)));
plot(ax2, Fdelft(2), smaxWerner(Fdelft(2)), 'ks', 'MarkerFaceColor', 'b', 'MarkerSize', 7, ...
     'DisplayName', sprintf('Delft model (F = %.2f)', Fdelft(2)));
yline(ax2, 2, '--r', 'Classical bound (S = 2)', 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
yline(ax2, 2*sqrt(2), ':k', 'Tsirelson bound (2\surd2)', 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
yline(ax2, Sexp, '-.b', sprintf('Measured S = %.2f (F_{eq} = %.3f)', Sexp, Fequiv), ...
      'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
xline(ax2, Fent,  '--k', 'HandleVisibility', 'off');
xline(ax2, Fchsh, '--k', 'HandleVisibility', 'off');
xlabel(ax2, 'Fidelity F'); ylabel(ax2, 'CHSH value S_{max}');
ylim(ax2, [0 3]); xlim(ax2, [0.25 1]);
legend(ax2, 'Location', 'northwest'); grid(ax2, 'on');

linkaxes([ax1 ax2], 'x');
title(tl, 'Werner states: entanglement vs CHSH violation');

% Order check: E_R <= E_F everywhere (E_R is the smaller, tighter measure).
assert(all(ERcurve <= EFcurve + 1e-12), 'Expected E_R <= E_F on the whole grid.');
disp('All checks passed.');


%% M5. RANDOM STATES AND FIGURE 2
%
% WHY THIS SECTION EXISTS. Up to M4 everything was tested on Werner and
% Bell-diagonal states, which are a tiny corner of the set of two-qubit
% states. The true Delft state is unknown, so any relation we want to use
% on it (CHSH value -> concurrence, fidelity -> concurrence) must hold for
% ANY two-qubit state. Here we test those relations numerically on 24000
% random states. This is evidence, not a proof: a bug in concurrence() or
% smaxHorodecki() would show up as a violated inequality, but passing does
% not prove the inequalities.
%
% WHY GINIBRE. We need MANY valid, very different density matrices. A matrix
% of random numbers is not a state, but G*G'/trace(G*G') is always
% Hermitian, positive and of trace 1. The number of columns K of the 4xK
% Gaussian matrix G is the rank of the state: K=4 mixed (Hilbert-Schmidt
% ensemble), K=2 rank 2, K=1 pure (Haar-random). Four ensembles are used so
% that the (C, S_max) plane is covered from noisy to pure states. Each has
% 6000 states.

rng(1);                         % reproducible M5 ensemble
nPerGroup = 6000;
Kvalues = [4 2 1];
nGroups = 4;
Nrandom = nPerGroup*nGroups;

rhoRandomSet = complex(zeros(4,4,Nrandom));
grp = zeros(Nrandom,1);
cursor = 0;

% STEP 1 - Groups 1-3: normalised Ginibre matrices G*G', ranks K = 4, 2, 1.
% K=4 states are mostly weakly entangled; K=1 pure states are the most
% entangled on average.
for g = 1:3
    K = Kvalues(g);
    for j = 1:nPerGroup
        G = randn(4,K) + 1i*randn(4,K);
        rho = G*G';
        rho = rho/trace(rho);
        cursor = cursor + 1;
        rhoRandomSet(:,:,cursor) = rho;
        grp(cursor) = g;
    end
end

% STEP 2 - Group 4: a random pure state mixed with white noise,
% rho = p|psi><psi| + (1-p) I/4 with p uniform in [0.3, 1]. These are the
% "pure state plus noise" states that resemble a real experiment.
for j = 1:nPerGroup
    psi = randn(4,1) + 1i*randn(4,1);
    psi = psi/norm(psi);
    p = 0.3 + 0.7*rand;
    rho = p*(psi*psi') + (1-p)*eye(4)/4;
    cursor = cursor + 1;
    rhoRandomSet(:,:,cursor) = rho;
    grp(cursor) = 4;
end
assert(cursor == Nrandom, 'Random-state generator produced the wrong number of states.');

% STEP 3 - Validate the first 1000 states: Hermitian, no negative
% eigenvalue, trace 1 (all to rounding precision). Only the first 1000
% (group 1) are checked, to save time; the recipes are the same for all.
nValidate = 1000;
hermErrors = zeros(nValidate,1);
minEigenvalues = zeros(nValidate,1);
traceErrors = zeros(nValidate,1);
for j = 1:nValidate
    rho = rhoRandomSet(:,:,j);
    hermErrors(j) = norm(rho-rho','fro');
    minEigenvalues(j) = min(real(eig(rho)));
    traceErrors(j) = abs(trace(rho)-1);
end
fprintf('\nM5 state validation (first %d states):\n', nValidate);
fprintf('  maximum Hermitian error = %.2e\n', max(hermErrors));
fprintf('  minimum eigenvalue      = %.2e\n', min(minEigenvalues));
fprintf('  maximum trace error     = %.2e\n', max(traceErrors));
assert(max(hermErrors) < 1e-12 && min(minEigenvalues) > -1e-12 && ...
       max(traceErrors) < 1e-12, 'Random-state validity check failed.');

% STEP 4 - Four quantities per state: concurrence C, best possible CHSH
% value S_max (Horodecki), singlet fidelity Fs, and the CHSH value S at
% Delft's FIXED (non-optimal) angles, which is what the experiment measures.
Crandom = zeros(Nrandom,1);
SmaxRandom = zeros(Nrandom,1);
FsRandom = zeros(Nrandom,1);
SdelftRandom = zeros(Nrandom,1);

for j = 1:Nrandom
    rho = rhoRandomSet(:,:,j);
    Crandom(j) = concurrence(rho);
    SmaxRandom(j) = smaxHorodecki(rho);
    FsRandom(j) = real(singlet'*rho*singlet);
    [SdelftRandom(j), ~] = chshAtAngles(rho, thA, thB);
end

% STEP 5 - Ensemble check: fraction of states with C > 0.68 (the Level-1
% bound of Delft). Compared with reference values; printed, NOT asserted
% (they are sampling statistics, not exact identities).
fracHighC = zeros(4,1);
for g = 1:4
    fracHighC(g) = mean(Crandom(grp == g) > 0.68);
end
fprintf('\nFraction of states with C > 0.68:\n');
fprintf('  K=4 Ginibre:       %.4f (reference about 0.0001)\n', fracHighC(1));
fprintf('  K=2 Ginibre:       %.4f (reference about 0.05)\n', fracHighC(2));
fprintf('  K=1 pure:          %.4f (reference about 0.40)\n', fracHighC(3));
fprintf('  noisy pure:        %.4f\n', fracHighC(4));
fprintf('  all ensembles:     %.4f (reference about 0.125)\n', mean(Crandom > 0.68));

% STEP 6 - The inequalities. A positive gap means the inequality holds.
%  (1) upper: S_max <= 2 sqrt(1+C^2) (Verstraete-Wolf). Entanglement
%      limits how large a CHSH value can be reached.
%  (2) lower: max(2,S_max) >= max(2, 2 sqrt2 C). Large entanglement forces
%      a large CHSH potential.
%  (3) Delft angles: S <= S_max <= 2 sqrt(1+C^2) gives
%      C >= sqrt((S/2)^2 - 1) for ANY angles, so the bound can be applied
%      to the S measured at fixed, non-optimal angles.
%  (4) fidelity: F <= (1+C)/2, i.e. C >= 2F-1.
%  (5) same bound for E_F: E_F(C) is increasing, so (4) carries over.
tolBounds = 1e-6;
gapUpper = 2*sqrt(1 + Crandom.^2) - SmaxRandom;
gapLower = max(2,SmaxRandom) - max(2,2*sqrt(2)*Crandom);
CfromDelft = sqrt(max((SdelftRandom/2).^2 - 1, 0));
gapDelft = Crandom - CfromDelft;
gapFidelityC = Crandom - (2*FsRandom - 1);
gapFidelityEF = EF(Crandom) - EF(max(2*FsRandom - 1, 0));

violationCounts = [sum(gapUpper < -tolBounds), ...
                   sum(gapLower < -tolBounds), ...
                   sum(gapDelft < -tolBounds), ...
                   sum(gapFidelityC < -tolBounds), ...
                   sum(gapFidelityEF < -tolBounds)];
gapNames = {'Verstraete-Wolf upper bound', ...
            'CHSH/concurrence lower bound', ...
            'Delft-angle concurrence bound', ...
            'Fidelity concurrence bound', ...
            'Fidelity entanglement-of-formation bound'};
allGaps = {gapUpper, gapLower, gapDelft, gapFidelityC, gapFidelityEF};

fprintf('\nM5 inequality checks (tolerance %.1e):\n', tolBounds);
for q = 1:numel(gapNames)
    fprintf('  %-42s violations = %d, smallest gap = %.3e\n', ...
        gapNames{q}, violationCounts(q), min(allGaps{q}));
    if violationCounts(q) > 0
        [worstGap, worstIndex] = min(allGaps{q});
        fprintf('    worst state %d: gap = %.3e, C = %.5f, Smax = %.5f, Fs = %.5f\n', ...
            worstIndex, worstGap, Crandom(worstIndex), ...
            SmaxRandom(worstIndex), FsRandom(worstIndex));
    end
end
% A clean run = the bounds survive all 24000 states (tolerance 1e-6).
assert(all(violationCounts == 0), 'At least one random-state bound was violated.');

% STEP 7 - FIGURE 2: allowed region of S_max versus C. The scatter must lie
% between the lower and the upper curve; the Werner curve runs inside.
Cgrid = linspace(0,1,500);
upperCurve = 2*sqrt(1 + Cgrid.^2);
lowerCurve = max(2, 2*sqrt(2)*Cgrid);
wernerCurve = 2*sqrt(2)*(2*Cgrid + 1)/3;

figure('Name','Figure 2: CHSH versus concurrence','NumberTitle','off');
hold on;
groupNames = {'Ginibre K=4','Ginibre K=2','Pure states K=1','Noisy pure'};
for g = 1:4
    idx = (grp == g);
    scatter(Crandom(idx), SmaxRandom(idx), 9, 'filled', ...
        'MarkerFaceAlpha',0.18, 'MarkerEdgeAlpha',0.18, ...
        'DisplayName',groupNames{g});
end
plot(Cgrid, upperCurve, 'k-', 'LineWidth',1.8, ...
    'DisplayName','Upper bound: 2 sqrt(1+C^2)');
plot(Cgrid, lowerCurve, 'k--', 'LineWidth',1.8, ...
    'DisplayName','Lower bound: max(2, 2 sqrt(2) C)');
plot(Cgrid, wernerCurve, 'Color',[0.1 0.45 0.75], 'LineWidth',1.8, ...
    'DisplayName','Werner-state curve');

% The measured Delft S with its 1-sigma band, and the concurrence it
% implies at S, S-sigma and S-2sigma (where the horizontal line of height S
% meets the upper curve: C >= sqrt((S/2)^2 - 1)).
yline(2, ':k', 'Local bound S=2', 'HandleVisibility','off');
yline(2*sqrt(2), ':', 'Tsirelson bound', 'HandleVisibility','off');
yline(Sexp, '-.', 'Delft measured S', 'HandleVisibility','off');
patch([0 1 1 0], [Sexp-sigmaS Sexp-sigmaS Sexp+sigmaS Sexp+sigmaS], ...
    [0.85 0.85 0.85], 'FaceAlpha',0.22, 'EdgeColor','none', ...
    'HandleVisibility','off');

SlevelsDelft = [Sexp, Sexp-sigmaS, Sexp-2*sigmaS];
ClevelsDelft = sqrt(max((SlevelsDelft/2).^2 - 1, 0));
for q = 1:3
    plot(ClevelsDelft(q), SlevelsDelft(q), 'ko', ...
        'MarkerFaceColor','w', 'MarkerSize',6, 'HandleVisibility','off');
    text(ClevelsDelft(q)+0.015, SlevelsDelft(q)+0.035, ...
        sprintf('C >= %.3f',ClevelsDelft(q)), 'FontSize',8);
end

% The Delft model state (M0) as a single point.
plot(Cmodel, SmaxModel, 'p', 'MarkerSize',12, ...
    'MarkerFaceColor',[0.85 0.25 0.15], 'MarkerEdgeColor','k', ...
    'DisplayName',sprintf('Delft model (C=%.2f, S=%.3f)',Cmodel,SmaxModel));

xlabel('Concurrence C');
ylabel('Maximum CHSH value S_{max}');
title('Figure 2: allowed CHSH values versus entanglement');
xlim([0 1]); ylim([0 3]);
grid on; box on;
legend('Location','southeast');
hold off;

% Numerical reference points of the upper curve (the Level-1 bounds of M6).
fprintf('\nUpper-bound intersections with Delft S values:\n');
fprintf('  S = %.4f -> C = %.3f\n', SlevelsDelft(1), ClevelsDelft(1));
fprintf('  S = %.4f -> C = %.3f\n', SlevelsDelft(2), ClevelsDelft(2));
fprintf('  S = %.4f -> C = %.3f\n', SlevelsDelft(3), ClevelsDelft(3));


%% M6. THE ASSUMPTION LADDER
%
% IDEA. The same experiment supports entanglement statements of different
% strength depending on what we are willing to assume. Stronger assumptions
% give bigger numbers but less trustworthy ones:
%   Level 1  assumes only "two-qubit state"            -> BOUND (from S)
%   Level 2  adds <YY>=<XX> and uses raw correlations  -> BOUND (from F)
%   Level 3  assumes the full Delft model state        -> ESTIMATE
% Levels 1 and 2 are lower bounds; Level 3 is a model-dependent estimate.

% STEP 1 - Collect the inputs already computed in M1-M3.
fprintf('\n\nM6 inputs:\n');
fprintf('  CHSH: S = %.4f +- %.4f\n', Sexp, sigmaS);
fprintf('  raw-data singlet fidelity: F = %.4f +- %.4f\n', Fdata, sigmaFdata);
fprintf('  model parameters: Fz = %.3f, V = %.3f +- %.3f\n', Fz, V, 0.06);

% STEP 2 - LEVEL 1: CHSH gives a lower bound on concurrence and E_F.
% For a two-qubit state, C >= sqrt(max((S/2)^2-1,0)) (the inequality tested
% in M5). We evaluate it at S, S-sigma and S-2sigma because the bound is
% very steep near S = 2 and the statistical error is large.
Slevel1 = [Sexp; Sexp-sigmaS; Sexp-2*sigmaS];
Clevel1 = sqrt(max((Slevel1/2).^2 - 1, 0));
EFlevel1 = EF(Clevel1);
fprintf('\nLevel 1 (CHSH lower bound):\n');
for q = 1:3
    fprintf('  S - %d sigma: C >= %.3f, E_F >= %.3f ebits\n', ...
        q-1, Clevel1(q), EFlevel1(q));
end

% STEP 3 - LEVEL 2: raw correlations give a fidelity F, reconstructed with
% the extra assumption <YY>=<XX> (equivalently, no |uu><dd| coherence).
% Twirling (averaging over random U(x)U) turns any state into the Werner
% state with the same F. Twirling is a local operation (with shared
% randomness), so it cannot create entanglement; both E_R and E_F are
% non-increasing under it. Hence E(rho) >= E(Werner(F)) for F > 1/2.
Flevel2 = [Fdata; Fdata-sigmaFdata];
assert(all(Flevel2 > 0.5), 'Level 2 Werner bounds require F > 1/2.');
ERlevel2 = ER(Flevel2);
EFlevel2 = EF(2*Flevel2 - 1);
fprintf('\nLevel 2 (raw-correlation fidelity bound):\n');
for q = 1:2
    fprintf('  F - %d sigma: E_R >= %.3f, E_F >= %.3f ebits\n', ...
        q-1, ERlevel2(q), EFlevel2(q));
end

% STEP 4 - LEVEL 3: propagate the uncertainty of V through the Delft model
% with a Monte Carlo (Fz held fixed). Why Monte Carlo and not the usual
% linear error propagation: E_R(F) and E_F(C) are nonlinear and clipped at
% 0, so the output distribution is asymmetric. We sample V ~ N(0.873,
% 0.06), push every sample through the formulas, and read the 16th, 50th
% and 84th percentiles (a 68% interval). This is a model-dependent
% estimate, not a bound.
% A Gaussian V sometimes exceeds Fz (non-positive model state). These draws
% are COUNTED and reported, not silently clipped.
rng(1);                         % reproducible Monte Carlo sample
nMC = 1e5;
Vmc = V + 0.06*randn(nMC,1);
Fmc = (Fz + Vmc)/2;
Cmc = max(Fz + Vmc - 1, 0);
unphysicalFraction = mean(Vmc > Fz);
ERmc = ER(Fmc);
EFmc = EF(Cmc);

ERsorted = sort(ERmc);
EFsorted = sort(EFmc);
i16 = max(1, round(0.16*nMC));
i50 = round(0.50*nMC);
i84 = min(nMC, round(0.84*nMC));

ERsummary = [ERsorted(i50), ERsorted(i16), ERsorted(i84)];   % [median, p16, p84]
EFsummary = [EFsorted(i50), EFsorted(i16), EFsorted(i84)];
fprintf('\nLevel 3 (Delft model, Monte Carlo; Fz fixed):\n');
fprintf('  E_R = %.3f (%.3f to %.3f) ebits\n', ERsummary(1), ERsummary(2), ERsummary(3));
fprintf('  E_F = %.3f (%.3f to %.3f) ebits\n', EFsummary(1), EFsummary(2), EFsummary(3));
fprintf('  Gaussian draws with V > Fz (nonphysical model states): %.1f%%\n', ...
    100*unphysicalFraction);

% Cross-check: the endpoints V -/+ sigma evaluated directly.
Vcheck = [V-0.06, V+0.06];
FcheckModel = (Fz + Vcheck)/2;
CcheckModel = max(Fz + Vcheck - 1, 0);
fprintf('  Endpoint check at V- and V+sigma:\n');
fprintf('    E_R = %.3f, %.3f\n', ER(FcheckModel(1)), ER(FcheckModel(2)));
fprintf('    E_F = %.3f, %.3f\n', EF(CcheckModel(1)), EF(CcheckModel(2)));

% STEP 5 - Summary table. CHSH alone gives no E_R bound (E_R needs F or a
% Bell-diagonal form), hence NaN in Level 1.
Level = ["Level 1"; "Level 2"; "Level 3"];
Assumption = [ ...
    "Two-qubit state; use measured CHSH value"; ...
    "Two-qubit state; raw-data symmetry <YY>=<XX>, then twirling"; ...
    "Delft model state; Bell-diagonal form; Fz fixed"];
ERcolumn = [NaN; ERlevel2(1); ERsummary(1)];
EFcolumn = [EFlevel1(1); EFlevel2(1); EFsummary(1)];
Type = ["Bound"; "Bound"; "Estimate"];
ladderTable = table(Level, Assumption, ERcolumn, EFcolumn, Type, ...
    'VariableNames', {'Level','Assumption','E_R_ebits','E_F_ebits','Type'});
fprintf('\nEntanglement assumption ladder:\n');
disp(ladderTable);

% STEP 6 - Consistency checks: a bound must not exceed the estimate, and
% E_R <= E_F wherever both exist.
assert(EFlevel1(1) <= EFsummary(1) + 1e-12, ...
    'Level 1 bound should not exceed the Level 3 estimate.');
assert(EFlevel2(1) <= EFsummary(1) + 1e-12, ...
    'Level 2 E_F bound should not exceed the Level 3 estimate.');
assert(ERlevel2(1) <= ERsummary(1) + 1e-12, ...
    'Level 2 E_R bound should not exceed the Level 3 estimate.');
assert(ERlevel2(1) <= EFlevel2(1) + 1e-12 && ...
       ERsummary(1) <= EFsummary(1) + 1e-12, ...
    'Expected E_R <= E_F at levels where both are available.');

% STEP 7 - Ladder figure. E_R (squares) and E_F (circles) have fixed
% colours. Bounds (Levels 1-2) have one-sided downward error bars (central
% value to -1 sigma); the Level 3 estimate has the 16th-84th percentile
% interval.
% FIX (v2): yticks must be strictly INCREASING, so Level 3 sits at y = 1 and
% Level 1 at y = 3, and the labels are listed in the same (increasing)
% order. The old code used yticks([3 2 1]), which MATLAB rejects.
% FIX (v2): only the first E_F and the only E_R carry a DisplayName, so the
% legend has one entry per measure.
colER = [0.85 0.33 0.10];
colEF = [0.00 0.45 0.74];
figure('Name','Entanglement assumption ladder','NumberTitle','off');
hold on;
yL1 = 3; yL2 = 2; yL3 = 1;
offset = 0.13;

% Level 1: E_F only, one-sided lower uncertainty.
errorbar(EFlevel1(1), yL1, EFlevel1(1)-EFlevel1(2), 0, 'horizontal', ...
    'LineStyle','none', 'Marker','o', 'Color',colEF, 'MarkerFaceColor',colEF, ...
    'LineWidth',1.5, 'CapSize',8, 'DisplayName','E_F');

% Level 2: E_R and E_F lower bounds with their -1 sigma values.
errorbar(ERlevel2(1), yL2+offset, ERlevel2(1)-ERlevel2(2), 0, 'horizontal', ...
    'LineStyle','none', 'Marker','s', 'Color',colER, 'MarkerFaceColor',colER, ...
    'LineWidth',1.5, 'CapSize',8, 'DisplayName','E_R');
errorbar(EFlevel2(1), yL2-offset, EFlevel2(1)-EFlevel2(2), 0, 'horizontal', ...
    'LineStyle','none', 'Marker','o', 'Color',colEF, 'MarkerFaceColor',colEF, ...
    'LineWidth',1.5, 'CapSize',8, 'HandleVisibility','off');

% Level 3: median and central 68% interval.
errorbar(ERsummary(1), yL3+offset, ...
    ERsummary(1)-ERsummary(2), ERsummary(3)-ERsummary(1), 'horizontal', ...
    'LineStyle','none', 'Marker','s', 'Color',colER, 'MarkerFaceColor',colER, ...
    'LineWidth',1.5, 'CapSize',8, 'HandleVisibility','off');
errorbar(EFsummary(1), yL3-offset, ...
    EFsummary(1)-EFsummary(2), EFsummary(3)-EFsummary(1), 'horizontal', ...
    'LineStyle','none', 'Marker','o', 'Color',colEF, 'MarkerFaceColor',colEF, ...
    'LineWidth',1.5, 'CapSize',8, 'HandleVisibility','off');

yticks([yL3 yL2 yL1]);                                    % increasing: 1 2 3
yticklabels({'L3: Delft model, F_z fixed', ...            % y = 1 (bottom)
             'L2: raw fidelity + twirling', ...           % y = 2
             'L1: CHSH, two-qubit assumption'});          % y = 3 (top)
xlabel('Entanglement (ebits)');
title('What the experiment says under increasingly strong assumptions');
xlim([0 1]); ylim([0.5 3.5]);
grid on; box on;
legend('Location','southeast');
hold off;

% STEP 8 - Extra numbers used in the conclusions.
% (a) What the Level 1 bound would be with 4x more trials: sigma scales as
%     1/sqrt(n), so sigma/2, assuming the SAME central value of S. This is a
%     projection, not a measurement.
sigmaS4 = sigmaS/2;
S4 = [Sexp; Sexp - sigmaS4; Sexp - 2*sigmaS4];
C4 = sqrt(max((S4/2).^2 - 1, 0));
EF4 = EF(C4);
% (b) Werner-equivalent fidelity of the measured S and its E_R (M4).
ERequiv = ER(Fequiv);
EFequiv = EF(2*Fequiv - 1);
% (c) Share of the Level 3 estimate that is backed by Level 1 (central).
shareL1 = EFlevel1(1)/EFsummary(1);

% STEP 9 - CONCLUSIONS (numbers are filled in from the calculations above).
fprintf('\n================ CONCLUSIONS (M6) ================\n');

fprintf(['\n1. Bell violation. S = %.2f +- %.2f exceeds the local bound 2 by %.1f sigma\n' ...
         '   (p = %.3f Gaussian, %.3f binomial). This supports non-local\n' ...
         '   correlations, but says nothing by itself about HOW MUCH entanglement.\n'], ...
         Sexp, sigmaS, zBell, pGauss, pBinom);

fprintf(['\n2. Level 1 (only "two qubits"): E_F >= %.2f ebits (C >= %.2f) at the central\n' ...
         '   value, E_F >= %.2f at -1 sigma and E_F >= %.2f at -2 sigma. The bound is\n' ...
         '   steep near S = 2, so an uncertainty of %.2f in S moves the guarantee from\n' ...
         '   about %.0f%% to about %.0f%% of an ebit. It is the most trustworthy level\n' ...
         '   (no model of the source or of the read-out), but the weakest in numbers.\n'], ...
         EFlevel1(1), Clevel1(1), EFlevel1(2), EFlevel1(3), 2*sigmaS, ...
         100*EFlevel1(1), 100*EFlevel1(3));

fprintf(['\n3. Level 2 (raw correlations, <YY>=<XX>, twirling): F = %.3f +- %.3f gives\n' ...
         '   E_F >= %.2f and E_R >= %.2f ebits (at -1 sigma: %.2f and %.2f). It is NOT\n' ...
         '   stronger than Level 1 in trust, since it needs the unmeasured <YY>=<XX>\n' ...
         '   and the two-qubit assumption; it is comparable in size. The raw data\n' ...
         '   include read-out and microwave-pulse errors, so it is conservative.\n'], ...
         Fdata, sigmaFdata, EFlevel2(1), ERlevel2(1), EFlevel2(2), ERlevel2(2));

fprintf(['\n4. Level 3 (Delft model): E_F = %.2f (%.2f to %.2f) and E_R = %.2f (%.2f to %.2f)\n' ...
         '   ebits. This is the number the physics of the source predicts, but it is\n' ...
         '   an estimate that cannot be derived from the Bell data alone: it depends on\n' ...
         '   Fz and V taken from the Supplementary Information.\n'], ...
         EFsummary(1), EFsummary(2), EFsummary(3), ERsummary(1), ERsummary(2), ERsummary(3));

fprintf(['\n5. Gap between levels. Only about %.0f%% of the Level 3 E_F is guaranteed by\n' ...
         '   the Bell test alone (Level 1, central value); the remaining %.2f ebits\n' ...
         '   are due to assumptions about the source, not to the CHSH result.\n' ...
         '   Reading "0.78 ebits" as a result of the Bell test would be a mistake.\n'], ...
         100*shareL1, EFsummary(1) - EFlevel1(1));

fprintf(['\n6. Statistics vs entanglement. A small p-value (Gaussian %.3f, binomial %.3f)\n' ...
         '   and a large entanglement bound are different statements: at -2 sigma the\n' ...
         '   data are barely above S = 2 and the certified E_F nearly vanishes. With 4x\n' ...
         '   more trials (sigma -> %.2f, same S) the projected bounds would be E_F >=\n' ...
         '   %.2f / %.2f / %.2f ebits at S, -1 sigma, -2 sigma (a projection only).\n'], ...
         pGauss, pBinom, sigmaS4, EF4(1), EF4(2), EF4(3));

fprintf(['\n7. Werner-equivalent view. Assuming a Werner-like state, S = %.2f corresponds\n' ...
         '   to F = %.3f, E_R = %.2f and E_F = %.2f ebits. This ignores read-out and\n' ...
         '   anisotropy, so it underestimates the model state (F = %.2f). Both fall\n' ...
         '   above the CHSH threshold F = %.3f, as expected for a violation.\n'], ...
         Sexp, Fequiv, ERequiv, EFequiv, Fmodel, Fchsh);

fprintf(['\n8. Caveats. (i) Level 3 assumes a Gaussian V; %.1f%% of draws give V > Fz\n' ...
         '   (non-positive states), and Fz is held fixed, so its error bars are too\n' ...
         '   small. (ii) The M5 check (24000 random states, %d violations of %d\n' ...
         '   inequalities) is numerical evidence, not a proof. (iii) E_R <= E_F holds\n' ...
         '   at every level, but E_R and E_F measure different things (distance to\n' ...
         '   separable states vs cost of creation). (iv) Everything assumes two\n' ...
         '   qubits per box; a device-independent statement would need much more.\n'], ...
         100*unphysicalFraction, sum(violationCounts), numel(violationCounts));

fprintf('\nSummary: the Bell data certify a modest but real amount of entanglement\n');
fprintf('(E_F >= %.2f ebits, central value); the model suggests about %.2f ebits;\n', ...
        EFlevel1(1), EFsummary(1));
fprintf('the difference is the price of the assumptions.\n');

%% ============================================================
%  LOCAL FUNCTIONS (they must stay at the end of the script)
% ============================================================

% CHECK
% Prints a test line and stops with an error if the value differs from the
% expected one by more than tol (largest absolute difference for arrays).
% Why: a clean run of the script then proves the tools work.
function check(name, value, expected, tol)
err = max(abs(value(:) - expected(:)));
if err <= tol, tag = ' ok '; else, tag = 'FAIL'; end
if isscalar(value)
    fprintf('[%s] %-44s %10.6f  (expected %10.6f)\n', tag, name, value, expected);
else
    fprintf('[%s] %-44s max error %.1e\n', tag, name, err);
end
assert(err <= tol, 'Test failed: %s', name);
end

% PAULI MATRICES
% sigma_x, sigma_y, sigma_z: the spin observables along x, y, z (+-1
% eigenvalues). Kept in one place so every function uses the same ones.
function [sx, sy, sz] = pauliMatrices()
sx = [0, 1; 1, 0];
sy = [0, -1i; 1i, 0];
sz = [1, 0; 0, -1];
end

% BINARY ENTROPY (bits)
% h2(p) = -p log2(p) - (1-p) log2(1-p). Why we need it: for two qubits the
% reduced state rho_A has only two eigenvalues (p, 1-p), so the entropy in
% Wootters' Eq. (2) is exactly h2(p). It is 1 at p = 0.5 (maximum
% uncertainty) and 0 at p = 0 or 1.
% The clamp keeps p inside [1e-12, 1-1e-12]: in floating point log2(0) is
% -Inf and 0*(-Inf) is NaN, while the true limit is 0 (0 log 0 = 0).
% Side effect: h2(0) returns about 4e-11, not exactly 0. The dot operators
% make it work element by element, so it accepts vectors.
function y = h2(p)
p = min(max(p, 1e-12), 1 - 1e-12);
y = -p.*log2(p) - (1-p).*log2(1-p);
end

% CONCURRENCE (Wootters 1998, Eqs. 4-10)
% Goal: a number C in [0,1] for any two-qubit state, with C = 0 exactly for
% separable states and C = 1 for maximally entangled ones (the singlet).
%
% 1) SPIN FLIP. For one qubit, |psi~> = sigma_y |psi*>, where * is complex
%    conjugation in the {up, down} basis and sigma_y = [0 -i; i 0]. It is
%    the time-reversal operation: it reverses the direction of the spin.
%    For two qubits the flip is applied to each qubit. With
%    Y = kron(sigma_y, sigma_y):  |psi~> = Y |psi*>,  and for a density
%    matrix  rho~ = Y rho* Y  (Y acts on the right and on the left).
%
% 2) PURE STATES. C(psi) = |<psi|psi~>|, the overlap of the state with its
%    own spin flip. Singlet: unchanged by the flip (up to a sign), so C = 1.
%    Product state, e.g. |up down>: mapped to an orthogonal state, C = 0.
%    Examples: a|00> + b|11> gives C = 2|ab|; a|00>+b|01>+c|10>+d|11>
%    gives C = 2|ad - bc|.
%
% 3) MIXED STATES. Entanglement is defined by a minimisation over all
%    decompositions, and Wootters solved it exactly. Take the square roots
%    of the eigenvalues of the matrix rho*rho~ and sort them,
%    lam1 >= lam2 >= lam3 >= lam4 (the matrix is not Hermitian, but its
%    eigenvalues are real and non-negative). Then
%        C(rho) = max(0, lam1 - lam2 - lam3 - lam4).
%    For a pure state only one lam is nonzero and it equals C(psi), so
%    step 3 contains step 2.
%
% WHY IT WORKS (idea of the proof, Wootters pp. 5-10):
% - Every decomposition of rho comes from mixing its eigenvectors with a
%   unitary matrix. One can choose the mixing so that all pure states in
%   the ensemble have the SAME concurrence, equal to lam1-lam2-lam3-lam4.
%   Since EF(C) is increasing and convex, no other decomposition can have a
%   smaller average entanglement, so this is the minimum.
% - If lam1 < lam2 + lam3 + lam4, rho can be written using product states
%   only, so C = 0 (separable).
%
% IN THE CODE: rhoTilde is rho~; eig(rho*rhoTilde) gives the lam_i squared;
% 'real' and 'max(...,0)' remove rounding noise (tiny imaginary or negative
% parts); sqrt gives the lam_i; sort(...,'descend') orders them; the last
% line is the formula, and min(1,.) clips rounding errors above 1.
function C = concurrence(rho)
[~, sy, ~] = pauliMatrices();
Y = kron(sy, sy);
rhoTilde = Y*conj(rho)*Y;
lam = sqrt(sort(max(real(eig(rho*rhoTilde)), 0), 'descend'));
C = max(0, min(1, lam(1) - lam(2) - lam(3) - lam(4)));
end

% SPIN OBSERVABLE ALONG AN ANGLE
% A = cos(th)*sigma_z + sin(th)*sigma_x: the +-1 observable for a spin
% measured along the direction at angle th from z towards x. (A^2 = identity,
% so its eigenvalues are +-1: these are the box outputs x, y.)
function A = spinOp(th)
[sx, ~, sz] = pauliMatrices();
A = cos(th)*sz + sin(th)*sx;
end

% CORRELATION MATRIX T
% T_ij = tr[ rho (sigma_i (x) sigma_j) ]. For +-1 spin observables along
% unit vectors a (box A) and b (box B), E(a,b) = sum_ij a_i T_ij b_j: T holds
% all the correlations of the state. kron(X,Y) puts X on the first qubit
% (box A) and Y on the second (box B), matching the basis order.
function T = corrMatrix(rho)
[sx, sy, sz] = pauliMatrices();
paulis = {sx, sy, sz};
T = zeros(3);
for r = 1:3
    for c = 1:3
        T(r, c) = real(trace(rho*kron(paulis{r}, paulis{c})));
    end
end
end

% MAXIMUM CHSH VALUE (Horodecki criterion)
% Best CHSH value over all measurement directions, for ideal detectors:
% S_max = 2*sqrt(m1 + m2), with m1 >= m2 the two largest eigenvalues of
% T'*T. S_max > 2 means the state can violate CHSH.
function S = smaxHorodecki(rho)
T = corrMatrix(rho);
m = sort(eig(T'*T), 'descend');
S = 2*sqrt(max(m(1) + m(2), 0));
end

% CHSH VALUE AT GIVEN ANGLES
% thA = [angle for input a = 0, angle for a = 1]; thB likewise for box B.
% E(a,b) = tr[ rho (A(thA_a) (x) A(thB_b)) ] and
% S = E(0,0) + E(0,1) + E(1,0) - E(1,1). E is returned as a 2x2 matrix whose
% (a+1, b+1) entry is E(a,b).
function [S, E] = chshAtAngles(rho, thA, thB)
E = zeros(2);
for a = 1:2
    for b = 1:2
        E(a, b) = real(trace(rho*kron(spinOp(thA(a)), spinOp(thB(b)))));
    end
end
S = E(1,1) + E(1,2) + E(2,1) - E(2,2);
end

% DELFT'S MEASUREMENT ANGLES (from Z, in the x-z plane)
% Box A: 0 (input 0, Z) and pi/2 (input 1, X). Box B: -3pi/4 - eps (input
% 0) and 3pi/4 + eps (input 1), with eps = 0.026*pi in the experiment. For
% eps = 0 these are the textbook optimal CHSH angles; the small eps
% compensates that ZZ correlations are stronger than XX.
function [thA, thB] = delftAngles(epsilon)
thA = [0, pi/2];
thB = [-3*pi/4 - epsilon, 3*pi/4 + epsilon];
end
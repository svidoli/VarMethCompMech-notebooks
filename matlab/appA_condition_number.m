function nfail = appA_condition_number()
%APPA_CONDITION_NUMBER  The condition number of a linear system.
%
% MATLAB/Octave version of the notebook appA_condition_number.ipynb, companion to
% "Variational Methods in Computational Mechanics" (S. Vidoli), Appendix A, Section
% "Condition Number of a Linear System".
%
% Every numerical method ends with a linear system K u = f. The data are never exact: at the
% very least they are rounded to the 16 significant digits of double precision. The condition
% number
%     kappa(K) = max over f, df of (|du|/|u|) / (|df|/|f|)
% is the largest factor by which a relative error in the data can be amplified in the
% solution. For a symmetric positive definite matrix, kappa = lambda_max/lambda_min.
%
% How to use it: change the parameters below and run again (>> appA_condition_number).

% ---------------------------------------------------------------- PARAMETERS
n    = 20;     % size of the matrices
p    = 10;     % the second matrix has eigenvalues lambda^p (the first has lambda = 0.1, 0.2, ..., 2)
seed = 0;      % random seed: change it to draw other eigenvectors and loads
% ---------------------------------------------------------------------------
nfail = 0;
if exist('rng') %#ok<EXIST>
  rng(seed);
else
  rand('twister', seed); randn('twister', seed); %#ok<RAND>
end
warning('off', 'MATLAB:nearlySingularMatrix'); warning('off', 'Octave:nearly-singular-matrix');

%% 1. Two matrices with the same eigenvectors
% K1 = Q Lambda Q' and K2 = Q Lambda^p Q', with the same random orthonormal eigenvectors (the
% columns of Q) and eigenvalues lambda_i = 0.1, 0.2, ... and lambda_i^p. The condition number
% is a property of the spectrum, not of the size of the entries: multiplying a matrix by 1000
% changes every entry and leaves kappa unchanged.
lam = (1:n)' / 10;
[Q, ~] = qr(randn(n));                       % random orthonormal matrix
K1 = Q * diag(lam) * Q';
K2 = Q * diag(lam.^p) * Q';

figure;
subplot(1, 2, 1); imagesc(K1); axis image; colorbar; title('K_1');
subplot(1, 2, 2); imagesc(K2); axis image; colorbar; title(sprintf('K_2 (eigenvalues to the power %d)', p));

ev1 = sort(eig((K1 + K1') / 2)); ev2 = sort(eig((K2 + K2') / 2));
fprintf('K1: lambda_max/lambda_min = %.3e,  cond = %.3e\n', ev1(end) / ev1(1), cond(K1));
fprintf('K2: lambda_max/lambda_min = %.3e,  cond = %.3e\n', ev2(end) / ev2(1), cond(K2));
fprintf('1000*K1: cond = %.3e\n', cond(1000 * K1));

%% 2. Perturbing the loads
% Solve with a load f and with a perturbed load f + df, and measure the amplification of the
% relative error. By linearity du = K^{-1} df.
amplification = @(K, f, df) (norm(K \ df) / norm(K \ f)) / (norm(df) / norm(f));
ntry = 2000; amp1 = zeros(ntry, 1); amp2 = zeros(ntry, 1);
for i = 1:ntry
  amp1(i) = amplification(K1, rand(n, 1), randn(n, 1));
  amp2(i) = amplification(K2, rand(n, 1), randn(n, 1));
end

figure; hold on;
edges = linspace(-3, 14, 70);                % bins of log10(amplification)
c1 = histc(log10(amp1), edges); c2 = histc(log10(amp2), edges); %#ok<HISTC>
stairs(10.^edges, c1); stairs(10.^edges, c2);
yl = [0, 1.05 * max([c1(:); c2(:)])];
plot(cond(K1) * [1 1], yl, 'b--'); plot(cond(K2) * [1 1], yl, 'r--');
set(gca, 'XScale', 'log'); xlabel('amplification of the relative error');
legend('K_1, random loads', 'K_2, random loads', 'kappa(K_1)', 'kappa(K_2)', 'Location', 'northeast');

% Surprise: with random loads the amplification is modest even for K2. A random load has
% components along all the eigenvectors; its response, and that of a random perturbation, are
% both dominated by the most compliant directions, and the ratio stays of order one.
% kappa is a WORST CASE. It is reached when the load acts along the stiffest direction (small
% response) and the perturbation along the most compliant one (large response):
v_stiff = Q(:, end); v_soft = Q(:, 1);       % eigenvectors of lambda_max and lambda_min
worst1 = amplification(K1, v_stiff, 1e-8 * v_soft);
worst2 = amplification(K2, v_stiff, 1e-8 * v_soft);
fprintf('K1: worst-case amplification = %.3e\n', worst1);
fprintf('K2: worst-case amplification = %.3e\n', worst2);

%% 3. Round-off does find the worst case
% We do not choose the errors of floating-point arithmetic: they hit every entry of K and f.
% Choose a displacement u, compute the load f = K u that produces it, solve back, and compare.
% The relative error grows like kappa*eps, with eps about 1e-16 the machine precision: we lose
% about log10(kappa) significant digits.
powers = 1:13; kappas = zeros(size(powers)); errors = zeros(size(powers));
for q = powers
  K = Q * diag(lam.^q) * Q';
  u = rand(n, 1);
  f = K * u;
  kappas(q) = cond(K);
  errors(q) = norm(K \ f - u) / norm(u);
end
figure;
loglog(kappas, errors, 'o-', kappas, kappas * eps, 'k--');
xlabel('kappa(K)'); legend('relative error of the computed u', 'kappa * eps', 'Location', 'northwest');

%% 4. Two matrices from the book
% * The stiffness matrix of a bar fixed at one end and divided into N equal linear elements is
%   (k/h) tridiag(-1, 2, -1), with a 1 in the last diagonal entry (the free end). Its condition
%   number grows like N^2: refining the mesh costs digits, but slowly.
% * The Gram matrix of the monomials 1, x, ..., x^(N-1) in L2(0,1), the Hilbert matrix of
%   Example "Monomials Are Nearly Parallel" in Chapter 4: its condition number grows
%   exponentially.
Ns = 2:40; k_bar = zeros(size(Ns)); k_hilbert = nan(size(Ns));
for N = Ns
  K = 2 * eye(N) - diag(ones(N-1, 1), 1) - diag(ones(N-1, 1), -1);
  K(N, N) = 1;
  k_bar(N - 1) = cond(K);
  if N <= 13
    i = 0:N-1;
    k_hilbert(N - 1) = cond(1 ./ (i' + i + 1));
  end
end
figure;
semilogy(Ns, k_bar, 'o-', Ns, 1.6 * Ns.^2, 'k:', Ns, k_hilbert, 's-', Ns([1 end]), [1 1] / eps, '--');
xlabel('N'); ylabel('kappa');
legend('bar stiffness matrix, N elements', '1.6 N^2', 'Hilbert matrix, N monomials', '1/machine epsilon', ...
       'Location', 'southeast');

%% Checks against the Python notebook
% The random numbers differ from those of numpy: only quantities that do not depend on them
% are compared.
fprintf('checks:\n');
kap2 = (n / 1)^p;                            % lambda_max/lambda_min of K2
nfail = nfail + vm_check('cond(K1) = lambda_max/lambda_min', [cond(K1), ev1(end)/ev1(1), cond(1000*K1)], (n/1) * [1 1 1], 1e-8);
nfail = nfail + vm_check('cond(K2)', cond(K2), kap2, 5e-2);
nfail = nfail + vm_check('worst-case amplification, K1 and K2', [worst1, worst2], [n, kap2], 5e-2);
nfail = nfail + vm_check('round-off error of a well conditioned solve', errors(1), 0, 1e-13, 'abs');
kN = (2 - 2*cos((2*40 - 1) * pi / (2*40 + 1))) / (2 - 2*cos(pi / (2*40 + 1)));
nfail = nfail + vm_check('cond of the bar stiffness matrix, N = 40', k_bar(end), kN, 1e-8);
nfail = nfail + vm_check('cond of the 5 x 5 Hilbert matrix', k_hilbert(4), 4.766073e5, 1e-5);

% Things to try
% 1. Change p: how many digits does the solve of Section 3 lose for p = 5? Does it match
%    log10(kappa)?
% 2. In Section 2, use loads with a large component along v_stiff (for instance
%    f = v_stiff + 0.01*rand(n,1)). How does the histogram change?
% 3. Two independent springs, a stiff one k_s and a soft one k_c, each restraining its own
%    degree of freedom, have the stiffness matrix diag(k_s, k_c). Check that kappa = k_s/k_c
%    and find the load and the perturbation that reach it.
% 4. In Section 4, make the bar stiffness vary along the axis (multiply the element stiffnesses
%    by a factor 100 in half of the bar). How does kappa change?

if nargout == 0, clear nfail; end
end

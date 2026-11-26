function nfail = ch06_cantilever_modes()
%CH06_CANTILEVER_MODES  The modes of a cantilever at work: a smooth load, a variable stiffness,
% a concentrated force.
%
% MATLAB/Octave version of the notebook ch06_cantilever_modes.ipynb, companion to "Variational
% Methods in Computational Mechanics" (S. Vidoli), Chapter 6, Section "The Method of
% Eigenfunctions", Example "The Modes of a Cantilever at Work".
%
% A cantilever of unit length, clamped at x = 0 and free at x = 1, minimizes the energy
%     E(w) = 1/2 int EI (w'')^2 dx - l(w),   w(0) = w'(0) = 0.
% For EI = 1 the operator of the problem is L w = w'''', and its eigenfunctions
%     phi_k'''' = lambda_k phi_k,  phi_k(0) = phi_k'(0) = 0,  phi_k''(1) = phi_k'''(1) = 0,
% are the vibration modes of the uniform cantilever. We use the first n of them as a Galerkin
% basis, w_n = sum_k U_k phi_k, K U = f, for three problems:
% 1. a smooth load, p = 1, EI = 1: K is diagonal and the solution is the series
%    w_n = sum_k l(phi_k) phi_k / lambda_k;
% 2. a variable stiffness, EI(x) = 1 - 0.3 exp(-100 (x - 1/2)^2), same load: the modes are no
%    longer eigenfunctions of (EI w'')'', and K is full;
% 3. a concentrated force P at x0 = 0.7, EI = 1: K is diagonal again, but the components
%    l(phi_k) = P phi_k(x0) of the load do not decay.
% The three beams are statically determinate: the bending moment M is known in closed form, and
% so is the exact solution, to which every approximation is compared.
%
% How to use it: change the parameters below and run again (>> ch06_cantilever_modes).

% ---------------------------------------------------------------- PARAMETERS
p      = 1.0;                % uniform load (problems 1 and 2)
dEI    = 0.3;                % depth of the dip of the stiffness (problem 2): EI = 1 - dEI exp(-(x - xd)^2 / wd^2)
xd     = 0.5; wd = 0.1;      % centre and width of the dip
P      = 1.0; x0 = 0.7;      % concentrated force and its point of application (problem 3)
n_max  = 100;                % largest number of modes
n_show = 7;                  % number of modes of the approximations plotted
% ---------------------------------------------------------------------------
nfail = 0;

%% 1. The modes of the uniform cantilever
% Setting lambda = mu^4, the general solution of phi'''' = mu^4 phi is
% phi = A cos(mu x) + B sin(mu x) + C cosh(mu x) + D sinh(mu x). The clamp gives C = -A, D = -B;
% the free end gives a homogeneous 2 x 2 system in A, B, with non-trivial solutions only if
%     1 + cos(mu) cosh(mu) = 0.
% Its roots approach (k - 1/2) pi very quickly, and we find them with a bracketing method
% (fzero) around these values. The eigenfunctions, normalized in L2(0,1), are
%     phi_k = cosh(mu_k x) - cos(mu_k x) - sigma_k (sinh(mu_k x) - sin(mu_k x)),
%     sigma_k = (sinh(mu_k) - sin(mu_k)) / (cosh(mu_k) + cos(mu_k)).
% For large mu the hyperbolic part is the difference of two huge numbers: we write it with
% exponentials, cosh(mu x) - sigma sinh(mu x) = [(1 - sigma) e^(mu x) + (1 + sigma) e^(-mu x)]/2,
% and compute 1 - sigma = (e^(-mu) + cos(mu) + sin(mu))/(cosh(mu) + cos(mu)) without
% cancellation.
md = cantilever_roots(n_max);
mu = md.mu; lam = mu.^4;

[xq, wq] = quadrature(1000, 16);   % x0 = 0.7 falls on an interval end: piecewise polynomials are integrated exactly
B = modes(md, n_max, xq);          % B{1}, ..., B{4}: the modes and their first three derivatives
fprintf('mu_k     :'); fprintf(' %.4f', mu(1:6)); fprintf('\n');
fprintf('lambda_k :'); fprintf(' %.1f', lam(1:6)); fprintf('\n');
G = (B{1} .* wq) * B{1}';
gram_dev = max(max(abs(G - eye(n_max))));
fprintf('L2 Gram matrix of %d modes: max |G - I| = %.1e\n', n_max, gram_dev);

xs = linspace(0, 1, 801);
Bs = modes(md, 4, xs);
figure; plot(xs, Bs{1}); grid on; xlabel('x');
legend('phi_1', 'phi_2', 'phi_3', 'phi_4', 'Location', 'southwest');
% Every mode is a sine wave plus two boundary layers, e^(-mu x) at the clamp and e^(mu (x-1)) at
% the free end; away from the ends phi_k is about sqrt(2) sin(mu_k x - pi/4), so that
% phi_k(1) = +-2.

%% 2. A smooth load
% For EI = 1 the stiffness matrix is diagonal, K_kh = lambda_k delta_kh, and each coordinate is
% computed on its own, U_k = l(phi_k)/lambda_k, with l(phi_k) = p int phi_k dx = 2 p sigma_k/mu_k.
% The exact solution is w = p x^2 (6 - 4x + x^2)/24. We measure the relative L2 error of the
% deflection w, the rotation w', the curvature w'' and the shear w'''.
x = xq;
w_p = {p * x.^2 .* (6 - 4*x + x.^2) / 24, p * x .* (3 - 3*x + x.^2) / 6, p * (1 - x).^2 / 2, -p * (1 - x)};
f_p = (B{1} * p) * wq';                      % = 2 p sigma_k / mu_k
U_p = f_p ./ lam;
err_p = rel_errors(U_p, w_p, B, wq);         % (4, n_max): one row per derivative

ns = 1:n_max;
fprintf('   n      w          w''         w''''        w''''''\n');
for n = [1 2 4 8 16 32]
  fprintf('%4d  ', n); fprintf('  %9.2e', err_p(:, n)); fprintf('\n');
end

figure;
for j = 1:4
  loglog(ns, err_p(j,:), 'o-', 'MarkerSize', 3); hold on;
end
for j = 1:4
  loglog(ns, err_p(j,10) * (ns / 10).^(j - 5.5), 'k:');
end
grid on; xlabel('number of modes n'); ylabel('relative L2 error');
title('uniform load: slopes -4.5, -3.5, -2.5, -1.5 (dotted)');
legend('w', 'w''', 'w''''', 'w''''''', 'Location', 'southwest');
% The components of the load decay like 1/k and the eigenvalues grow like k^4: the coordinates
% decay like k^(-5). Each derivative of phi_k brings a factor mu_k ~ k, so the error of the j-th
% derivative decreases like n^(j - 9/2): each derivative costs one order of convergence. The
% shear force w''' is the last to converge, and near the free end, where w''' does not vanish
% but every phi_k''' does, it never quite does.

%% 3. A variable stiffness, with the same modes
% Now EI(x) = 1 - 0.3 exp(-100 (x - 1/2)^2): a smooth, localized weakening. The modes of the
% uniform cantilever are no longer eigenfunctions of (EI w'')'', but they still satisfy the
% essential conditions, and they are still a basis. The stiffness matrix
%     K_kh = int EI phi_k'' phi_h'' dx = lambda_k delta_kh - 0.3 int exp(...) phi_k'' phi_h'' dx
% is full: a diagonal matrix plus a perturbation. The bending moment is still M = p (1-x)^2/2,
% the exact curvature is w'' = M/EI, and the exact energy is E(w) = -1/2 int M^2/EI dx; the
% relative error in the energy norm follows from the energy of w_n alone,
%     |w - w_n|_a / |w|_a = sqrt((E(w_n) - E(w)) / (-E(w))).
EI = 1 - dEI * exp(-((xq - xd) / wd).^2);
M = p * (1 - xq).^2 / 2;
E_ex = -0.5 * sum(wq .* M.^2 ./ EI);
K_full = (B{3} .* (EI .* wq)) * B{3}';
K_full = (K_full + K_full') / 2;
D = sqrt(diag(K_full));
fprintf('K / sqrt(diag K diag K), first 6 x 6 block:\n');
fprintf([repmat('%7.3f', 1, 6) '\n'], (K_full(1:6, 1:6) ./ (D(1:6) * D(1:6)'))');

E0 = -0.5 * sum(wq .* M.^2);                 % uniform beam, for comparison
err_E = zeros(1, n_max); err_K2 = zeros(1, n_max);
for n = ns
  U = K_full(1:n, 1:n) \ f_p(1:n);
  err_E(n)  = sqrt(max(-0.5 * (U' * f_p(1:n)) - E_ex, 0) / -E_ex);
  err_K2(n) = sqrt((((U' * B{3}(1:n,:) - M ./ EI).^2) * wq') / (((M ./ EI).^2) * wq'));
end
err_E0 = sqrt(max(-0.5 * cumsum(U_p .* f_p) - E0, 0) / -E0)';
fprintf('\n   n   energy error (EI var.)  energy error (EI = 1)  curvature error (EI var.)\n');
for n = [1 2 4 8 16 32 64]
  fprintf('%4d   %12.2e          %12.2e          %12.2e\n', n, err_E(n), err_E0(n), err_K2(n));
end

figure;
subplot(1, 2, 1);
loglog(ns, err_E, 'o-', ns, err_E0, 's-', 'MarkerSize', 3); grid on;
xlabel('number of modes n'); ylabel('relative error in energy');
legend('variable EI', 'EI = 1', 'Location', 'southwest');
subplot(1, 2, 2); hold on;
Mx = p * (1 - xs).^2 / 2; EIx = 1 - dEI * exp(-((xs - xd) / wd).^2);
plot(xs, Mx ./ EIx, 'k', 'LineWidth', 2.5); plot(xs, Mx, 'k:');
leg = {'exact, variable EI', 'exact, EI = 1'};
for n = unique([n_show, 2 * n_show])
  U = K_full(1:n, 1:n) \ f_p(1:n);
  Bn = modes(md, n, xs);
  plot(xs, U' * Bn{3}); leg{end+1} = sprintf('%d modes', n); %#ok<AGROW>
end
grid on; xlabel('x'); title('curvature w'''''); legend(leg, 'Location', 'northeast');
% The off-diagonal terms are at most a few percent of the diagonal ones: the matrix is a small
% perturbation of a diagonal one, and perfectly conditioned. The dip of the stiffness is smooth,
% the exact solution is smooth, and the error decreases as fast as for the uniform beam; only,
% the modes must be numerous enough to resolve the width of the dip: with seven modes, whose
% shortest half-wave is about pi/mu_7 = 0.15, the bump of the curvature is caught, but not its
% shape. The eigenfunctions of a simpler problem are a good basis for a problem "not too far
% away", provided its essential boundary conditions are the same.

%% 4. A concentrated force
% Back to EI = 1, with a force P at x0: l(v) = P v(x0). In one dimension this functional is
% bounded on H2, and the Riesz theorem applies: the solution has finite energy. But it is less
% regular than before: the shear w''' = -P for x < x0, 0 beyond, jumps at x0, and w is not in
% H4. The matrix is still diagonal, U_k = P phi_k(x0)/lambda_k, but the components of the load
% do not decay.
in = x < x0;
w_P = {in .* (P * x.^2 .* (3*x0 - x) / 6) + ~in .* (P * x0^2 * (3*x - x0) / 6), ...
       in .* (P * x .* (2*x0 - x) / 2)    + ~in .* (P * x0^2 / 2), ...
       in .* (P * (x0 - x)), ...
       in .* (-P)};
B0 = modes(md, n_max, x0);
f_P = P * B0{1};
U_P = f_P ./ lam;
err_P = rel_errors(U_P, w_P, B, wq);
fprintf('   n      w          w''         w''''        w''''''\n');
for n = [1 2 4 8 16 32 64]
  fprintf('%4d  ', n); fprintf('  %9.2e', err_P(:, n)); fprintf('\n');
end

figure;
subplot(1, 2, 1);
for j = 1:4
  loglog(ns, err_P(j,:), 'o-', 'MarkerSize', 3); hold on;
end
for j = 1:4
  loglog(ns, err_P(j,10) * (ns / 10).^(j - 4.5), 'k:');
end
grid on; xlabel('number of modes n'); ylabel('relative L2 error');
title('force at x_0: slopes -3.5, -2.5, -1.5, -0.5 (dotted)');
legend('w', 'w''', 'w''''', 'w''''''', 'Location', 'southwest');
subplot(1, 2, 2); hold on;
plot(xs, -P * (xs < x0), 'k', 'LineWidth', 2.5); leg = {'exact'};
for n = unique([n_show, 4 * n_show])
  Bn = modes(md, n, xs);
  plot(xs, U_P(1:n)' * Bn{4}); leg{end+1} = sprintf('%d modes', n); %#ok<AGROW>
end
grid on; xlabel('x'); title('shear w'''''''); legend(leg, 'Location', 'southeast');
% The coordinates now decay like k^(-4) instead of k^(-5), and every error loses one order:
% n^(-3.5) for the deflection, n^(-1.5) for the curvature, hence n^(-3/2) for the energy, and
% only n^(-1/2) for the shear, which oscillates around its jump like a Fourier series around a
% discontinuity (the Gibbs phenomenon). The deflection is still excellent; the shear force is
% not. A basis of smooth functions is not the right tool for a solution with a jump: functions
% with local support, with a node at x0, are (Section 6.3).

%% Checks against the Python notebook
fprintf('checks:\n');
nfail = nfail + vm_check('roots mu_1..mu_6', mu(1:6), [1.8751 4.6941 7.8548 10.9955 14.1372 17.2788], 1e-4, 'abs');
nfail = nfail + vm_check('L2 orthonormality of the modes', gram_dev, 0, 1e-11, 'abs');
if isequal([p, dEI, xd, wd, P, x0, n_max], [1, 0.3, 0.5, 0.1, 1, 0.7, 100])
  ref = [1.42e-02 3.64e-02 9.03e-02 2.56e-01; 1.08e-03 4.17e-03 2.00e-02 9.84e-02; 6.04e-05 4.04e-04 3.89e-03 3.62e-02; ...
         2.89e-06 3.64e-05 7.06e-04 1.29e-02; 1.30e-07 3.23e-06 1.26e-04 4.59e-03; 5.79e-09 2.86e-07 2.23e-05 1.62e-03];
  nfail = nfail + vm_check('uniform load: errors of w, w'', w'''', w''''''', err_p(:, [1 2 4 8 16 32])', ref, 1e-2);
  ref = [6.90e-02 9.03e-02 7.00e-02; 5.62e-02 2.00e-02 6.09e-02; 3.29e-02 3.89e-03 3.55e-02; 1.06e-02 7.06e-04 1.13e-02; ...
         6.56e-04 1.26e-04 6.98e-04; 2.20e-05 2.23e-05 2.17e-05; 3.89e-06 3.95e-06 3.84e-06];
  nn = [1 2 4 8 16 32 64];
  nfail = nfail + vm_check('variable EI: energy and curvature errors', [err_E(nn)', err_E0(nn)', err_K2(nn)'], ref, 3e-2);
  ref = [1.41e-02 4.62e-02 1.09e-01 3.03e-01; 3.66e-03 1.61e-02 6.86e-02 2.88e-01; 2.12e-04 2.00e-03 1.89e-02 1.81e-01; ...
         3.11e-05 4.58e-04 8.18e-03 1.38e-01; 2.42e-06 6.86e-05 2.67e-03 9.47e-02; 2.31e-07 1.29e-05 9.78e-04 6.78e-02; ...
         1.91e-08 2.17e-06 3.36e-04 4.75e-02];
  nfail = nfail + vm_check('concentrated force: errors of w, w'', w'''', w''''''', err_P(:, nn)', ref, 1e-2);
else
  fprintf('  parameters changed: no reference values\n');
end

% Things to try
% 1. Set dEI = 0.0: problem 2 becomes problem 1, and the matrix K is diagonal again.
% 2. Make the dip narrower, wd = 0.02: how many modes are needed before the error starts to
%    decrease fast? Compare the width of the dip with the half-wavelength pi/mu_n of the last
%    mode.
% 3. Make the dip deeper, dEI = 0.9, and print the off-diagonal terms of K: is K still a small
%    perturbation of a diagonal matrix? Does the convergence suffer?
% 4. Move the force to the free end, x0 = 1.0: now l(phi_k) = +-2P and the shear w''' = -P is
%    constant on the whole beam, yet the series must reproduce it with functions whose third
%    derivative vanishes at x = 1. Where does the error of w''' concentrate?
% 5. Put the force at a node of a mode, for instance x0 = 0.5: which coordinates U_k vanish,
%    and why?

if nargout == 0, clear nfail; end
end

% ------------------------------------------------------------------------------------------
function md = cantilever_roots(n)
% Roots mu_k of 1 + cos(mu) cosh(mu) = 0, with sigma_k and 1 - sigma_k (columns).
  mu = zeros(n, 1);
  opt = optimset('TolX', eps);
  for k = 1:n
    a = (k - 0.5) * pi;
    mu(k) = fzero(@(m) 1 + cos(m) * cosh(m), [a - 0.6, a + 0.6], opt);
  end
  den = cosh(mu) + cos(mu);
  md.mu  = mu;
  md.sg  = (sinh(mu) - sin(mu)) ./ den;               % sigma_k
  md.smn = (exp(-mu) + cos(mu) + sin(mu)) ./ den;     % 1 - sigma_k, without cancellation
end

function B = modes(md, n, x)
% Values and first three derivatives of the first n modes at the points x (a row):
% B{1} = phi, B{2} = phi', B{3} = phi'', B{4} = phi''', each n x numel(x).
  m = md.mu(1:n); s = md.sg(1:n); s1 = md.smn(1:n);
  ep = s1 .* exp(m * x) / 2;                          % (1 - sigma) e^(mu x)/2
  em = (1 + s) .* exp(-m * x) / 2;                    % (1 + sigma) e^(-mu x)/2
  c = cos(m * x); sn = sin(m * x);
  B = {ep + em - c + s .* sn, ...
       m    .* (ep - em + sn + s .* c), ...
       m.^2 .* (ep + em + c - s .* sn), ...
       m.^3 .* (ep - em - sn - s .* c)};
end

function [x, w] = quadrature(nq, ng)
% Gauss-Legendre points and weights (rows) on (0,1) divided into nq equal intervals.
  [g, wg] = vm_gauss(ng);
  X = ((0:nq-1) + (g' + 1) / 2) / nq;                 % ng x nq: one column per interval
  W = repmat(wg' / 2 / nq, 1, nq);
  x = X(:)'; w = W(:)';
end

function out = rel_errors(U, exact, B, wq)
% Relative L2 errors of w, w', w'', w''' of w_n = sum U_k phi_k, for n = 1 .. numel(U).
  nU = numel(U); out = zeros(4, nU);
  for j = 1:4
    part = cumsum(U(:) .* B{j}(1:nU,:), 1);           % partial sums, (n, points)
    out(j,:) = sqrt((((part - exact{j}).^2) * wq') / ((exact{j}.^2) * wq'))';
  end
end

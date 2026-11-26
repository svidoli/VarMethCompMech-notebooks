function nfail = ch04_riesz_bar()
%CH04_RIESZ_BAR  Solving a bar with the Riesz theorem: a truncated series in an orthonormal
% polynomial basis.
%
% MATLAB/Octave version of the notebook ch04_riesz_bar.ipynb, companion to "Variational Methods
% in Computational Mechanics" (S. Vidoli), Chapter 4, Section "Dual Spaces and the Riesz
% Representation Theorem" and Example "Coercivity of the Bar: the Poincare Inequality in
% Action".
%
% A bar of length 1, clamped at x = 0 and free at x = 1, has stiffness k(x) and carries a
% distributed load f(x) and a tip force F. Its displacement u in V = {v in H1(0,1): v(0) = 0}
% solves
%     a(u, v) = l(v) for all v in V,   a(u, v) = int k u' v' dx,   l(v) = int f v dx + F v(1).
% When 0 < k_min <= k(x) <= k_max the form a is bounded and coercive: the hypotheses of
% Lax-Milgram hold. Since a is also symmetric, it is an inner product on V, the energy inner
% product, and the solution is the Riesz representative of the load in that inner product. If
% (e_i) is an orthonormal basis for a,
%     u = sum_i l(e_i) e_i .
% Truncating the series after N terms gives an approximation u_N; this script builds the e_i
% from the monomials by Gram-Schmidt and watches how fast u_N approaches u, first for a smooth
% stiffness, then for a stiffness that jumps.
%
% How to use it: change the parameters below and run again (>> ch04_riesz_bar).

% ---------------------------------------------------------------- PARAMETERS
N_max   = 12;           % largest number of basis functions x, x^2, ..., x^N_max
N_plot  = [1 2 4 8];    % truncations shown in the plots
F       = 0.0;          % tip force at x = 1 (the distributed load is f = 1)
k_left  = 1.5;          % jumping bar: stiffness on (0, x_jump) ...
k_right = 0.5;          % ... and on (x_jump, 1)
x_jump  = 0.5;
% ---------------------------------------------------------------------------
nfail = 0;

%% 1. Ingredients: quadrature, monomials, Gram-Schmidt
% Integrals are computed with Gauss-Legendre quadrature on (0, x_jump) and (x_jump, 1)
% separately, 60 points each, so that piecewise-constant stiffnesses are integrated exactly.
% Each function is stored through its values and derivatives at the quadrature points and its
% tip value v(1): this is all that a and l need.
%
% The starting functions x, x^2, ..., x^N all satisfy v(0) = 0. Gram-Schmidt in the energy
% inner product (local function gram_schmidt, at the end of the file) makes them orthonormal
% FOR THE GIVEN k: change the stiffness and the basis changes. We orthogonalize twice against
% the previous functions ("twice is enough"), because the monomials are nearly parallel and a
% single pass loses orthogonality in double precision (see ch04_angle_basis).
%
% To plot u_N and the axial force k u_N' on a fine grid we need the basis functions everywhere,
% not only at the quadrature points. Gram-Schmidt is linear: each e_i is a fixed combination of
% the monomials, e_i = sum_j C_ij x^j, and gram_schmidt returns the matrix C as well, by
% repeating every operation on the rows of the identity matrix.
[x1, w1] = gauss_ab(0, x_jump, 60); [x2, w2] = gauss_ab(x_jump, 1, 60);
q.x = [x1, x2]; q.w = [w1, w2]; q.F = F; q.N_max = N_max; q.N_plot = N_plot;

%% 2. A smooth bar: k(x) = 3/2 - x
% The bar softens towards its free end: k_min = 1/2 at x = 1, k_max = 3/2 at x = 0. The axial
% force is fixed by equilibrium alone, n(x) = 1 - x + F, hence
%     u'(x) = (1 - x + F)/(3/2 - x),   u(x) = x + (1/2 - F) log(1 - 2x/3).
% The solution is analytic on [0, 1], and the polynomials should have no difficulty.
k_s  = @(x) 1.5 - x;
u_s  = @(x) x + (0.5 - F) * log(1 - 2 * x / 3);
du_s = @(x) (1 - x + F) ./ (1.5 - x);

fprintf('Lax-Milgram constants: Lambda = %g,  alpha = %.4f\n', 1.5, 0.5 / 1.5);
rs = riesz_bar(k_s, u_s, du_s, 'smooth', q);
plot_case(k_s, u_s, du_s, rs, 'smooth k', q);
% Already with N = 4 the curves are indistinguishable from the exact ones, both for the
% displacement and for the axial force.

%% 3. A bar whose stiffness jumps
% Now k = k_left on (0, x_jump) and k = k_right on (x_jump, 1), as in a bar made of two
% materials. Lax-Milgram still applies: the theory does not care about the jump. The axial
% force is the same as before, continuous, but the strain u' = n/k jumps at x_jump and the
% displacement has a kink there.
k_j  = @(x) k_left * (x < x_jump) + k_right * (x >= x_jump);
du_j = @(x) (1 - x + F) ./ k_j(x);
prim = @(s) (1 + F) * s - s.^2 / 2;                       % primitive of n(s) = 1 - s + F
u_j  = @(x) (x < x_jump) .* prim(x) / k_left ...
          + (x >= x_jump) .* (prim(x_jump) / k_left + (prim(x) - prim(x_jump)) / k_right);

fprintf('Lax-Milgram constants: Lambda = %g,  alpha = %.4f\n', max(k_left, k_right), min(k_left, k_right) / 1.5);
rj = riesz_bar(k_j, u_j, du_j, 'jump', q);
plot_case(k_j, u_j, du_j, rj, 'jumping k', q);
% The displacement is still fairly good, but the axial force is not. Equilibrium says it is the
% straight line 1 - x + F, continuous across the interface; the approximate one, k u_N', jumps
% there, because u_N' is a polynomial, continuous everywhere, while k jumps. Each u_N is the
% best approximation of u in the energy norm among the polynomials of degree N vanishing at
% x = 0; no polynomial can have the kink of u.

%% 4. How fast does the truncated series converge?
% The relative error in the energy norm, |u - u_N|_a / |u|_a. By Pythagoras, its square is
% 1 - sum_{i <= N} l(e_i)^2 / |u|_a^2: Parseval's identity, read backwards.
Ns = 1:N_max;
figure; semilogy(Ns, rs.err, 'o-', Ns, rj.err, 's-'); grid on;
xlabel('N (number of basis functions)'); ylabel('|u - u_N|_a / |u|_a');
legend('smooth k', 'jumping k', 'Location', 'southwest');
fprintf(' N   smooth      jump\n');
for N = Ns
  fprintf('%2d   %.2e   %.2e\n', N, rs.err(N), rj.err(N));
end
% For the smooth bar the error drops by a roughly constant factor at each new function:
% exponential convergence, until round-off takes over, a little beyond the default N_max = 12.
% For the jumping bar the error decreases like a power of N, slowly: doubling N gains little.
% Same theorem, same basis-building recipe, very different outcomes. The cure is not more
% polynomials but a different basis, one whose functions may have a kink at x_jump: piecewise
% polynomials, which is the idea of the finite element method.

%% Checks against the Python notebook
fprintf('checks:\n');
nfail = nfail + vm_check('a(e_i, e_j) = identity, both bars', [rs.orth, rj.orth], [0 0], 1e-13, 'abs');
if isequal([N_max, F, k_left, k_right, x_jump], [12, 0, 1.5, 0.5, 0.5])
  nfail = nfail + vm_check('smooth bar: Parseval sum and energy', [rs.parseval, rs.energy], 0.2746530722 * [1 1], 1e-8);
  nfail = nfail + vm_check('jumping bar: Parseval sum and energy', [rj.parseval, rj.energy], [0.2730833729, 0.2777777778], 1e-7);
  ref_s = [3.00e-01 8.37e-02 2.28e-02 6.18e-03 1.67e-03 4.48e-04 1.20e-04 3.23e-05 8.68e-06 2.33e-06 6.25e-07 1.68e-07];
  ref_j = [3.16e-01 2.77e-01 2.74e-01 2.11e-01 2.06e-01 1.78e-01 1.72e-01 1.57e-01 1.52e-01 1.42e-01 1.37e-01 1.30e-01];
  nfail = nfail + vm_check('smooth bar: energy errors, N = 1..12', rs.err, ref_s, 2e-2);
  nfail = nfail + vm_check('jumping bar: energy errors, N = 1..12', rj.err, ref_j, 1e-2);
else
  fprintf('  parameters changed: no reference values\n');
end

% Things to try
% 1. Set k_right = k_left: the jump disappears and the polynomials recover the exact solution,
%    a polynomial of degree 2, as soon as N = 2.
% 2. Make the jump stronger (k_right = 0.05, a damaged region): the coercivity constant alpha
%    drops and the error of the jumping bar grows. Does the rate of convergence change?
% 3. Move the interface to x_jump = 1/3. Does it matter where the kink is?
% 4. Increase N_max to 20. The orthogonality check stays perfect, yet beyond N = 14 or so the
%    smooth-bar error GROWS and the Parseval sum exceeds |u|_a^2: in double precision the new
%    monomials are almost combinations of the previous ones, and what Gram-Schmidt extracts
%    from them, and normalizes, is round-off. The cure is a better-conditioned starting set
%    (Legendre polynomials, for instance), not more digits.
% 5. Add a tip force, F = 1. Only the coordinates l(e_i) change: the basis depends on k, not on
%    the load.

if nargout == 0, clear nfail; end
end

% ------------------------------------------------------------------------------------------
function [x, w] = gauss_ab(a, b, n)
% Gauss-Legendre points and weights on (a, b).
  [xg, wg] = vm_gauss(n);
  x = (b - a) / 2 * xg + (a + b) / 2;
  w = (b - a) / 2 * wg;
end

function [val, der, tip] = monomials(N, x)
% Values and derivatives of x^n, n = 1..N, at the points x (one row per function); tip values.
  n = (1:N)';
  val = x.^n;
  der = n .* x.^(n - 1);
  tip = ones(N, 1);
end

function [Ev, Ed, Et, C] = gram_schmidt(val, der, tip, kw)
% Orthonormalize the functions (rows) in the inner product a(u,v) = int k u' v'.
% kw = k .* weights at the quadrature points. C: the combination matrix, e_i = sum_j C_ij x^j.
  N = size(val, 1);
  Ev = val; Ed = der; Et = tip; C = eye(N);
  for n = 1:N
    for pass = 1:2                                          % orthogonalize twice
      for j = 1:n-1
        c = sum(kw .* Ed(n,:) .* Ed(j,:));                  % a(current function, e_j)
        Ev(n,:) = Ev(n,:) - c * Ev(j,:);
        Ed(n,:) = Ed(n,:) - c * Ed(j,:);
        Et(n)   = Et(n)   - c * Et(j);
        C(n,:)  = C(n,:)  - c * C(j,:);
      end
    end
    nrm = sqrt(sum(kw .* Ed(n,:).^2));
    Ev(n,:) = Ev(n,:) / nrm; Ed(n,:) = Ed(n,:) / nrm; Et(n) = Et(n) / nrm; C(n,:) = C(n,:) / nrm;
  end
end

function r = riesz_bar(k_fun, u_exact, du_exact, name, q)
% Truncated Riesz series for the bar: energy errors, coordinates l(e_i), combination matrix.
  xq = q.x; wq = q.w; N_max = q.N_max;
  k = k_fun(xq);
  [val, der, tip] = monomials(N_max, xq);
  [Ev, Ed, Et, C] = gram_schmidt(val, der, tip, k .* wq);
  G = (Ed .* (wq .* k)) * Ed';
  r.orth = max(max(abs(G - eye(N_max))));
  fprintf('%s: largest deviation of a(e_i, e_j) from the identity = %.1e\n', name, r.orth);
  coef = Ev * wq' + q.F * Et;                               % l(e_i), with f = 1: the Fourier coordinates of u
  energy = sum(wq .* u_exact(xq)) + q.F * u_exact(1.0);     % |u|_a^2 = l(u)  (Clapeyron)
  err = zeros(1, N_max);
  for N = 1:N_max
    du_N = coef(1:N)' * Ed(1:N,:);
    err(N) = sqrt(sum(wq .* k .* (du_exact(xq) - du_N).^2) / energy);
  end
  r.parseval = sum(coef.^2); r.energy = energy; r.err = err; r.coef = coef; r.C = C;
  fprintf('%s: Parseval check, sum l(e_i)^2 = %.10f,  |u|_a^2 = %.10f\n', name, r.parseval, energy);
end

function plot_case(k_fun, u_exact, du_exact, r, name, q)
  x = linspace(0, 1, 801);
  [val, der] = monomials(q.N_max, x);
  figure; leg = {};
  for N = q.N_plot
    cN = r.coef(1:N)' * r.C(1:N,:);                         % u_N in the monomial basis
    subplot(1, 2, 1); hold on; plot(x, cN * val);
    subplot(1, 2, 2); hold on; plot(x, k_fun(x) .* (cN * der));
    leg{end+1} = sprintf('N = %d', N); %#ok<AGROW>
  end
  leg{end+1} = 'exact';
  subplot(1, 2, 1); plot(x, u_exact(x), 'k--'); xlabel('x'); title([name ': displacement u_N']);
  legend(leg, 'Location', 'northwest');
  subplot(1, 2, 2); plot(x, k_fun(x) .* du_exact(x), 'k--'); xlabel('x'); title([name ': axial force k u_N''']);
  legend(leg, 'Location', 'northeast');
end

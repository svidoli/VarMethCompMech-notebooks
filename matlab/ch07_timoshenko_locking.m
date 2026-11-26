function nfail = ch07_timoshenko_locking()
%CH07_TIMOSHENKO_LOCKING  Shear locking in a Timoshenko cantilever, and two cures.
%
% MATLAB/Octave version of the notebook ch07_timoshenko_locking.ipynb, companion to "Variational
% Methods in Computational Mechanics" (S. Vidoli), Chapter 7, Section "From Penalty to Lagrange
% Multiplier", Example "Locking and Its Two Cures".
%
% In dimensionless form, with s in (0,1), a Timoshenko cantilever under a load p minimizes
%     E_T(w, theta) = int ( c/(2 eta) (w' - theta)^2 + 1/2 (theta')^2 - p w ) ds,
%     w(0) = theta(0) = 0,
% where w is the deflection, theta the rotation of the cross section, c = mu/Y and
% eta = (rho/L)^2 the square of the slenderness. We take c = 1. For a uniform load p the beam
% is statically determinate: the shear force is Q = p (1 - s), the bending moment
% theta' = p (1-s)^2/2, and
%     theta = p/6 (1 - (1-s)^3),
%     w = p (s/6 - (1 - (1-s)^4)/24) + eta p (s - s^2/2),   w(1) = p (1/8 + eta/2),
% the second part of w being the shear deflection, w' - theta = eta Q.
%
% We compare three discretizations:
% (a) linear w and theta, shear integral computed exactly (two Gauss points): it LOCKS;
% (b) the same fields, shear integral computed with ONE Gauss point: this is the mixed method
%     with linear w, theta and a piecewise constant shear force;
% (c) QUADRATIC w and linear theta, exact integration: a richer space for the deflection.
%
% How to use it: change the parameters below and run again (>> ch07_timoshenko_locking).

% ---------------------------------------------------------------- PARAMETERS
eta     = 1e-4;       % square of the slenderness, (rho/L)^2;  L/t = 20 gives about 2e-4
Ne      = 20;         % number of elements
ref     = 1.0;        % mesh grading: nodes at (i/Ne)^ref; ref > 1 refines near the clamp
loading = 'uniform';  % 'uniform' (p = 1) or 'tip' (a force P = 1 at s = 1)
% ---------------------------------------------------------------------------
nfail = 0;

%% 1. The finite elements
% On each element the deflection is interpolated by Lagrange polynomials of degree kw (1 or 2)
% and the rotation by linear ones. The element stiffness is the sum of the bending part,
% int (theta')^2, always integrated exactly, and the shear part, 1/eta int (w' - theta)^2,
% integrated with ng Gauss points. The unknowns are ordered as all the nodal deflections first,
% then all the nodal rotations; the clamp removes w(0) and theta(0). See the local functions
% lagrange, timoshenko, shear_force and exact at the end of the file.
meth = struct('name', {'(a) linear, full integration', '(b) linear, one-point shear', '(c) quadratic w, full'}, ...
              'kw', {1, 1, 2}, 'ng', {2, 1, 3});

%% 2. Deflection and shear force
% The left plot shows the deflection at the nodes, the right one the shear force, recovered
% from the strain as (w_h' - theta_h)/eta. The exact solutions are dashed.
s = linspace(0, 1, 401);
col = {'r', 'b', 'g'};
figure; tip = zeros(1, 3);
for k = 1:3
  sol = timoshenko(eta, Ne, meth(k).kw, meth(k).ng, ref, loading);
  subplot(1, 2, 1); hold on; plot(sol.x, sol.W, [col{k} 'o-'], 'MarkerSize', 3);
  [S, V] = shear_force(sol, 6);
  subplot(1, 2, 2); hold on; plot(S, V, col{k});
  [we, te] = exact(sol.x, eta, loading);
  tip(k) = sol.W(end) / we(end);
  [~, ~, QS] = exact(S, eta, loading);
  eQ = sqrt(trapz(S, (V - QS).^2) / trapz(S, QS.^2));
  fprintf('%-30s tip/exact = %.4f   max nodal error: w %.1e, theta %.1e   L2 error of the shear force: %.3g %%\n', ...
          meth(k).name, tip(k), max(abs(sol.W - we)), max(abs(sol.Th - te)), 100 * eQ);
end
[we, ~, Qe] = exact(s, eta, loading);
subplot(1, 2, 1); plot(s, we, 'k--'); grid on; xlabel('s');
title(sprintf('deflection w, eta = %g, %d elements', eta, Ne));
legend(meth(1).name, meth(2).name, meth(3).name, 'exact', 'Location', 'northwest');
subplot(1, 2, 2); plot(s, Qe, 'k--'); grid on; xlabel('s'); ylim([-1, 2.5]);
title('shear force (w_h'' - theta_h)/eta');
% Element (a) is far too stiff, and its shear force, the product of a tiny strain and a huge
% stiffness 1/eta, swings wildly from one element to the next. Element (b) has the right
% deflection, and a piecewise constant shear force equal to the exact one at the midpoints.
% Element (c) is right as well, and its shear force is exact.

%% 3. The locking factor
% Section 7.1.2 shows that each linear element with full integration adds a spurious shear
% strain, and multiplies the bending stiffness by 1 + c h^2/(12 eta). In a statically
% determinate beam the deflection is reduced, roughly, by the same factor. We check it on the
% tip deflection, as a function of eta.
etas = logspace(-7, -1, 25);
figure; Nlist = [4 20 100];
for i = 1:3
  N = Nlist(i); ratio = zeros(size(etas)); ratio_b = zeros(size(etas));
  for j = 1:numel(etas)
    ratio(j)   = tip_ratio(etas(j), N, 1, 2);
    ratio_b(j) = tip_ratio(etas(j), N, 1, 1);
  end
  semilogx(etas, ratio, [col{i} 'o'], 'MarkerSize', 4); hold on;
  semilogx(etas, 1 ./ (1 + (1/N)^2 ./ (12 * etas)), [col{i} '-']);
  semilogx(etas, ratio_b, [col{i} 'x'], 'MarkerSize', 4);
end
grid on; xlabel('eta = (rho/L)^2'); ylabel('tip deflection / exact');
title('dots: full integration; lines: 1/(1 + h^2/12 eta); crosses: one-point rule');

eta_tab = [1e-2 1e-4 1e-6]; tab = zeros(3, 3, 3);       % (method, mesh, eta)
fprintf('tip deflection / exact (uniform load)\n');
fprintf('%-30s%4s   %s\n', ' ', 'Ne', sprintf('eta = %-9g', eta_tab));
for k = 1:3
  for i = 1:3
    for j = 1:3
      tab(k, i, j) = tip_ratio(eta_tab(j), Nlist(i), meth(k).kw, meth(k).ng);
    end
    fprintf('%-30s%4d   %s\n', meth(k).name, Nlist(i), sprintf('%-15.4f', tab(k, i, :)));
  end
end

%% 4. Why: the size of the discrete constraint space
% As eta -> 0 every method tends to the minimizer over G_h, the discrete fields with zero shear
% energy. Its dimension is the number of zero eigenvalues of the shear part of the stiffness
% matrix (with the clamp). Element (a) has none: G_h = {0}, the beam cannot bend without shear.
% Elements (b) and (c) have one per element: every continuous piecewise linear rotation, with a
% deflection whose slope matches it (on average in (b), exactly in (c)).
dimG = zeros(3, 2); Nk = [4 20];
for k = 1:3
  fprintf('%s', meth(k).name);
  for i = 1:2
    [dimG(k, i), n] = shear_kernel(Nk(i), meth(k).kw, meth(k).ng);
    fprintf(' | %d el.: dim G_h = %d of %d unknowns', Nk(i), dimG(k, i), n);
  end
  fprintf('\n');
end

%% Checks against the Python notebook
fprintf('checks:\n');
nfail = nfail + vm_check('dimension of G_h (4 and 20 elements)', dimG, [0 0; 4 20; 4 20], 0, 'abs');
ref_tab = cat(3, [0.6707 0.9804 0.9992; 1 1 1; 0.9800 0.9992 1.0000], ...
                 [0.0192 0.3246 0.9231; 1 1 1; 0.9792 0.9992 1.0000], ...
                 [0.0002 0.0048 0.1071; 1 1 1; 0.9792 0.9992 1.0000]);
nfail = nfail + vm_check('tip deflection / exact, 3 methods x 3 meshes x 3 eta', tab, ref_tab, 1e-4, 'abs');
if isequal([eta, Ne, ref], [1e-4, 20, 1]) && strcmp(loading, 'uniform')
  nfail = nfail + vm_check('tip deflection / exact, default parameters', tip, [0.3246 1.0000 0.9992], 1e-4, 'abs');
else
  fprintf('  parameters changed: no reference values for Section 2\n');
end

% Things to try
% 1. Thicker and thinner beams. Set eta = 1e-2 (a stocky beam, L/t about 3): locking is mild.
%    Then eta = 1e-6: element (a) gives half a percent of the deflection with 20 elements. How
%    many elements does it need for an error of 1%? Compare with the rule of thumb "elements
%    shorter than the thickness".
% 2. A tip force. Set loading = 'tip'. Element (b) is still free of locking, but its tip
%    deflection is no longer exact: with the uniform load the exactness was a gift of the load,
%    not a property of the element.
% 3. A graded mesh. With ref = 2 the elements near the clamp are shorter. Does grading help
%    element (a)? (The locking factor depends on the length of each element.)
% 4. Round-off. Push eta down to 1e-10 and watch the nodal errors of elements (b) and (c): the
%    stiffness matrix contains 1/eta, and its condition number grows accordingly. The mixed
%    formulation, with eta in front of the complementary energy, does not suffer from this.
% 5. Another mixed formulation. In the course exercise from which this script is drawn, the
%    shear force Q and the bending moment M are independent unknowns, continuous and piecewise
%    linear like w and theta, and the solution is a stationary point of
%    int ( -eta/(2c) Q^2 - 1/2 M^2 - Q' w - (M' + Q) theta - p w ), with Q(1) = M(1) = 0 imposed
%    and the clamp left natural: the derivatives have moved from the displacements to the
%    forces, as in the third mixed form of the Euler beam (Section 7.2). Check that the
%    stationarity conditions are the equations of the beam, write the matrices and solve: is
%    the computed shear force exact?

if nargout == 0, clear nfail; end
end

% ------------------------------------------------------------------------------------------
function [N, dN] = lagrange(k, x)
% Lagrange shape functions of degree k on (0,1) and their derivatives at the point x (rows).
  if k == 1
    N = [1 - x, x]; dN = [-1, 1];
  else
    N  = [(1 - x) * (1 - 2*x), 4 * x * (1 - x), x * (2*x - 1)];
    dN = [4*x - 3, 4 - 8*x, 4*x - 1];
  end
end

function [x, w] = gauss01(n)
% Gauss-Legendre points and weights on (0,1).
  [g, wg] = vm_gauss(n);
  x = (g + 1) / 2; w = wg / 2;
end

function sol = timoshenko(eta, Ne, kw, ng, ref, loading)
% Solve the cantilever. sol.x: the mesh; sol.W: nodal w (on the vertices); sol.Th: nodal theta;
% sol.U: all the unknowns (deflections first, then rotations).
  x  = linspace(0, 1, Ne + 1).^ref;
  h  = diff(x);
  nw = kw * Ne + 1;                                    % number of deflection unknowns
  n  = nw + Ne + 1;
  K = zeros(n); F = zeros(n, 1);
  [xb, wb] = gauss01(3); [xs, ws] = gauss01(ng);
  for e = 1:Ne
    d = [kw * (e - 1) + (1:kw+1), nw + e, nw + e + 1]; he = h(e);
    Ke = zeros(numel(d)); Fe = zeros(numel(d), 1);
    for g = 1:3                                        % bending and load, exact
      Nw = lagrange(kw, xb(g)); [~, dNt] = lagrange(1, xb(g));
      chi = [0 * Nw, dNt / he];
      Ke = Ke + wb(g) * he * (chi' * chi);
      if strcmp(loading, 'uniform')
        Fe = Fe + wb(g) * he * [Nw, 0, 0]';
      end
    end
    for g = 1:ng                                       % shear, ng Gauss points
      [~, dNw] = lagrange(kw, xs(g)); Nt = lagrange(1, xs(g));
      gam = [dNw / he, -Nt];
      Ke = Ke + ws(g) * he / eta * (gam' * gam);
    end
    K(d, d) = K(d, d) + Ke; F(d) = F(d) + Fe;
  end
  if strcmp(loading, 'tip'), F(nw) = 1.0; end
  free = setdiff(1:n, [1, nw + 1]);
  U = zeros(n, 1); U(free) = K(free, free) \ F(free);
  sol.x = x; sol.h = h; sol.U = U; sol.kw = kw; sol.ng = ng; sol.eta = eta; sol.nw = nw;
  sol.W = U(1:kw:nw)'; sol.Th = U(nw+1:end)';
end

function [S, V] = shear_force(sol, npt)
% Points and values of the shear force (w_h' - theta_h)/eta; with one Gauss point the shear
% force is constant on each element, equal to its value at the midpoint.
  kw = sol.kw; nw = sol.nw; Ne = numel(sol.h);
  S = zeros(1, Ne * npt); V = zeros(1, Ne * npt); i = 0;
  for e = 1:Ne
    dw = kw * (e - 1) + (1:kw+1); dt = [nw + e, nw + e + 1]; he = sol.h(e);
    for xi = linspace(0, 1, npt)
      if sol.ng == 1, xr = 0.5; else, xr = xi; end
      [~, dNw] = lagrange(kw, xr); Nt = lagrange(1, xr);
      i = i + 1;
      S(i) = sol.x(e) + xi * he;
      V(i) = (dNw / he * sol.U(dw) - Nt * sol.U(dt)) / sol.eta;
    end
  end
end

function [w, th, Q] = exact(s, eta, loading)
% Exact w, theta and shear force Q of the cantilever.
  if strcmp(loading, 'uniform')
    w  = s/6 - (1 - (1 - s).^4)/24 + eta * (s - s.^2/2);
    th = (1 - (1 - s).^3)/6;
    Q  = 1 - s;
  else
    w  = s.^2/2 - s.^3/6 + eta * s;
    th = s - s.^2/2;
    Q  = ones(size(s));
  end
end

function r = tip_ratio(eta, Ne, kw, ng)
% Tip deflection over the exact one, uniform load and uniform mesh.
  sol = timoshenko(eta, Ne, kw, ng, 1.0, 'uniform');
  r = sol.W(end) / exact(1.0, eta, 'uniform');
end

function [dimG, nfree] = shear_kernel(Ne, kw, ng)
% Number of zero eigenvalues of the shear part of the stiffness matrix (with the clamp).
  h = 1 / Ne; nw = kw * Ne + 1; n = nw + Ne + 1;
  Ks = zeros(n);
  [xs, ws] = gauss01(ng);
  for e = 1:Ne
    d = [kw * (e - 1) + (1:kw+1), nw + e, nw + e + 1];
    for g = 1:ng
      [~, dNw] = lagrange(kw, xs(g)); Nt = lagrange(1, xs(g));
      gam = [dNw / h, -Nt];
      Ks(d, d) = Ks(d, d) + ws(g) * h * (gam' * gam);
    end
  end
  free = setdiff(1:n, [1, nw + 1]);
  A = Ks(free, free);
  ev = eig((A + A') / 2);
  dimG = sum(ev < 1e-10 * max(ev)); nfree = numel(free);
end

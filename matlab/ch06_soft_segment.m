function nfail = ch06_soft_segment()
%CH06_SOFT_SEGMENT  A cantilever with a soft segment: vibration modes and finite elements.
%
% MATLAB/Octave version of the notebook ch06_soft_segment.ipynb, companion to "Variational
% Methods in Computational Mechanics" (S. Vidoli), Chapter 6, Section "A Priori Error
% Estimates", Example "A Cantilever with a Soft Segment".
%
% The cantilever of ch06_cantilever_modes: unit length, clamped at x = 0, free at x = 1, uniform
% load p = 1. Its bending stiffness is now EI = 1, except on the segment 0.4 < x < 0.6, where it
% drops to EI = 0.7 (a weakened or damaged region): a JUMP instead of the smooth dip of the
% previous script. The Galerkin (Ritz) method minimizes
%     E(w) = int (1/2 EI (w'')^2 - p w) dx,   w(0) = w'(0) = 0,
% over the span of N trial functions, by solving K U = f with K_ij = int EI phi_i'' phi_j'' dx
% and f_i = int p phi_i dx.
%
% The beam is statically determinate: the bending moment is M = p (1-x)^2/2 whatever the
% stiffness, and the curvature w'' = M/EI JUMPS at x = 0.4 and x = 0.6. The exact energy
% E(w) = -1/2 int M^2/EI dx is known, and the relative error in the energy norm follows from
% the energy of the approximation alone:
%     |w - w_h|_a / |w|_a = sqrt((E(w_h) - E(w)) / (-E(w))).
%
% Two bases:
% 1. the vibration modes of the UNIFORM cantilever, the same functions of ch06_cantilever_modes;
% 2. the Hermite cubic finite elements on a uniform mesh, two unknowns per node, either with
%    nodes at the two jumps of the stiffness (Ne a multiple of 5) or with nodes elsewhere.
%
% How to use it: change the parameters below and run again (>> ch06_soft_segment).

% ---------------------------------------------------------------- PARAMETERS
EI_soft = 0.7;                % stiffness of the soft segment (EI = 1 elsewhere); 1.0 = uniform beam
x1 = 0.4; x2 = 0.6;           % ends of the soft segment
p       = 1.0;                % uniform load
N_modes = [1 2 4 6 8 10 16 20 32 40 64 80];   % numbers of vibration modes
Ne_al   = [5 10 15 20 30];    % Hermite elements with nodes at x1, x2 (N = 2 Ne unknowns)
Ne_nal  = [3 6 12 24 48];     % Hermite elements with nodes elsewhere
N_show  = 10;                 % number of unknowns of the approximations plotted
% ---------------------------------------------------------------------------
nfail = 0;

%% 1. Ingredients
% Every integral is computed with Gauss-Legendre quadrature on a subdivision of (0, 1) into
% 1200 equal intervals: the jumps of the stiffness and the nodes of every mesh used below fall
% on interval ends, so piecewise smooth integrands are integrated to round-off. Each basis
% function is stored through its values and curvatures at the quadrature points (one row per
% function), which is all that K and f need. Besides the error we compute the condition number
% of K after a diagonal scaling, D^(-1/2) K D^(-1/2) with D = diag(K), which is what we get by
% normalizing every basis function in energy.
EI = @(x) 1 + (EI_soft - 1) * (x > x1 & x < x2);
[xq, wq] = quadrature(1200, 8);
E_exact = -0.5 * sum(wq .* (0.5 * p * (1 - xq).^2).^2 ./ EI(xq));
fprintf('exact energy = %.10f\n', E_exact);
g.xq = xq; g.wq = wq; g.EIq = EI(xq); g.p = p; g.E_exact = E_exact;

%% 2. The two bases
% Vibration modes of the uniform cantilever: phi_k'''' = mu_k^4 phi_k, clamped at x = 0, free
% at x = 1, with 1 + cos(mu_k) cosh(mu_k) = 0; the hyperbolic part is written with decaying
% exponentials, as in ch06_cantilever_modes. They know nothing about the soft segment.
%
% Hermite cubics: on each element of length h, with s = (x - x_e)/h, the four shape functions
%     N1 = 1 - 3s^2 + 2s^3,  N2 = h (s - 2s^2 + s^3),  N3 = 3s^2 - 2s^3,  N4 = h (s^3 - s^2)
% multiply the displacement and the rotation at the left node and at the right node. The clamp
% removes the two unknowns of the node x = 0.
md = cantilever_roots(100);
basis_modes   = @(N, x) modes(md, N, x);
basis_hermite = @(Ne, x) hermite(Ne, x);

%% 3. Error and conditioning
cases = {'modes', basis_modes, N_modes, 1; ...
         'Hermite, nodes at jumps', basis_hermite, Ne_al, 2; ...
         'Hermite, other nodes', basis_hermite, Ne_nal, 2};
res = cell(3, 1);
for c = 1:3
  fprintf('\n%s\n   N   energy error   kappa(scaled K)\n', cases{c, 1});
  sizes = cases{c, 3}; rows = zeros(numel(sizes), 3);
  for i = 1:numel(sizes)
    [phi, d2] = cases{c, 2}(sizes(i), xq);
    [err, ks] = galerkin(phi, d2, g);
    rows(i,:) = [cases{c, 4} * sizes(i), err, ks];
    fprintf('%4d   %10.2e   %9.2e\n', rows(i,:));
  end
  res{c} = rows;
end

figure; mk = {'o-', 's-', 'v-'};
for c = 1:3
  loglog(res{c}(:,1), res{c}(:,2), mk{c}); hold on;
end
grid on; xlabel('number of unknowns N'); ylabel('relative error in energy');
legend(cases{:, 1}, 'Location', 'southwest');
% * The modes of the uniform cantilever, which converged like n^(-2.5) for the smooth dip of
%   ch06_cantilever_modes, now converge like N^(-1/2): they are smooth functions, and no finite
%   combination of them can follow a jump of the curvature. They remain perfectly conditioned:
%   K is almost diagonal.
% * Hermite elements with nodes at the jumps converge like h^2 ~ N^(-2), as for a smooth
%   stiffness: inside each element the solution is smooth, and the error estimates apply
%   element by element.
% * The same elements with nodes elsewhere drop to N^(-1/2), like the modes: an element that
%   contains a jump of the curvature must approximate it with a cubic.
% The condition number of the finite element matrices grows like N^4, whatever the scaling: the
% fourth-order operator represents, on a mesh of size h, wavelengths as short as h, with
% stiffness of order h^(-4).

%% 4. Curvature and bending moment
xs = ((0:999) + 0.5) / 1000;                 % plotting points, never exactly on a node or a jump
M_ex = 0.5 * p * (1 - xs).^2;
show = {'modes', basis_modes, N_show; ...
        'Hermite, nodes at jumps', basis_hermite, floor(N_show / 2); ...
        'Hermite, other nodes', basis_hermite, floor(N_show / 2) + 1};
figure; leg = {'exact'};
subplot(1, 2, 1); hold on; plot(xs, M_ex ./ EI(xs), 'k', 'LineWidth', 2.5);
subplot(1, 2, 2); hold on; plot(xs, M_ex, 'k', 'LineWidth', 2.5);
for c = 1:3
  [phi, d2] = show{c, 2}(show{c, 3}, xq);
  [~, ~, U] = galerkin(phi, d2, g);
  [~, d2s] = show{c, 2}(show{c, 3}, xs);
  subplot(1, 2, 1); plot(xs, U' * d2s);
  subplot(1, 2, 2); plot(xs, EI(xs) .* (U' * d2s));
  leg{end+1} = sprintf('%s, N = %d', show{c, 1}, numel(U)); %#ok<AGROW>
end
subplot(1, 2, 1); grid on; xlabel('x'); title('curvature w_h'''''); legend(leg, 'Location', 'northeast');
subplot(1, 2, 2); grid on; xlabel('x'); title('bending moment M_h = EI w_h'''''); legend(leg, 'Location', 'northeast');
% The modes smear the jumps of the curvature over the whole beam, and their bending moment
% jumps where the exact one is continuous. The Hermite elements with nodes at x = 0.4 and 0.6
% follow the jumps exactly.
%
% A closer look at them. Their nodal displacements and rotations are exact: EI is constant on
% each element, the exact solution is a quartic there, and the argument of Section 6.3.1
% applies. The bending moment M_h = EI w_h'' is linear on each element, and differs from the
% exact parabola by -p h^2/12 at the nodes and +p h^2/24 at the midpoints, whatever the
% stiffness; it is exact at the two Gauss points of each element, s = 1/2 +- 1/(2 sqrt(3)).
Ne = Ne_al(1); h = 1 / Ne;
[phi, d2] = hermite(Ne, xq);
[~, ~, U] = galerkin(phi, d2, g);
xn = (0:Ne) * h;
xl = [1e-9, xn(2:end) - 1e-9];               % left limits at the nodes (right limit at the clamp)
[~, d2n] = hermite(Ne, xl);
dM_nodes = EI(xl) .* (U' * d2n) - 0.5 * p * (1 - xn).^2;
fprintf('M_h - M at the nodes (left limits):'); fprintf(' %.6f', dM_nodes);
fprintf('   -p h^2/12 = %.6f\n', -p * h^2 / 12);
gp = ((0:Ne-1)' + 0.5 + [-1, 1] / (2 * sqrt(3))) * h;
gp = reshape(gp', 1, []);                    % the two Gauss points of each element
[~, d2g] = hermite(Ne, gp);
dM_gauss = max(abs(EI(gp) .* (U' * d2g) - 0.5 * p * (1 - gp).^2));
fprintf('max |M_h - M| at the Gauss points: %.2e\n', dM_gauss);

[~, d2s] = hermite(Ne, xs);
figure; hold on;
plot(xs, M_ex, 'k', 'LineWidth', 2.5);
plot(xs, EI(xs) .* (U' * d2s));
plot(gp, 0.5 * p * (1 - gp).^2, 'o', 'MarkerSize', 4);
grid on; xlabel('x'); title('bending moment');
legend('exact M', sprintf('Hermite, %d elements', Ne), 'Gauss points', 'Location', 'northeast');

%% Checks against the Python notebook
fprintf('checks:\n');
nfail = nfail + vm_check('M_h - M = -p h^2/12 at the nodes', dM_nodes, -p * h^2 / 12 * ones(1, Ne + 1), 1e-5);
nfail = nfail + vm_check('M_h = M at the Gauss points', dM_gauss, 0, 1e-10, 'abs');
if isequal([EI_soft, x1, x2, p], [0.7, 0.4, 0.6, 1]) && isequal(N_modes, [1 2 4 6 8 10 16 20 32 40 64 80]) ...
   && isequal(Ne_al, [5 10 15 20 30]) && isequal(Ne_nal, [3 6 12 24 48])
  nfail = nfail + vm_check('exact energy', E_exact, -0.0257234286, 5e-9);
  ref = [8.48e-02 7.85e-02 5.54e-02 4.20e-02 3.50e-02 3.31e-02 2.63e-02 2.38e-02 1.93e-02 1.70e-02 1.36e-02 1.20e-02];
  nfail = nfail + vm_check('modes: energy errors', res{1}(:,2), ref, 1e-2);
  ref = [1.00 1.13 1.30 1.39 1.43 1.45 1.48 1.49 1.49 1.49 1.49 1.49];
  nfail = nfail + vm_check('modes: condition numbers', res{1}(:,3), ref, 1e-2);
  nfail = nfail + vm_check('Hermite, nodes at jumps: energy errors', res{2}(:,2), [6.85e-03 1.71e-03 7.61e-04 4.28e-04 1.90e-04], 3e-2);
  nfail = nfail + vm_check('Hermite, nodes at jumps: condition numbers', res{2}(:,3), [3.64e+03 5.41e+04 2.70e+05 8.51e+05 4.29e+06], 1e-2);
  nfail = nfail + vm_check('Hermite, other nodes: energy errors', res{3}(:,2), [5.93e-02 3.54e-02 2.84e-02 1.84e-02 1.39e-02], 1e-2);
  nfail = nfail + vm_check('Hermite, other nodes: condition numbers', res{3}(:,3), [5.62e+02 7.33e+03 1.11e+05 1.76e+06 2.81e+07], 1e-2);
else
  fprintf('  parameters changed: no reference values\n');
end

% Things to try
% 1. Set EI_soft = 1.0 (uniform beam): the modes diagonalize K exactly, and the Hermite elements
%    give the exact energy up to the h^4 error of the cubic interpolation of a quartic.
% 2. Make the soft segment much softer, EI_soft = 0.1: does the rate of convergence change, or
%    only the constant?
% 3. Move the soft segment to x1 = 0.33, x2 = 0.5 and check which meshes now have nodes at the
%    jumps.
% 4. Modes that know about the jumps. Compute the vibration modes of the ACTUAL beam
%    numerically: assemble, on a mesh of 40 elements (nodes at the jumps), the Hermite
%    stiffness matrix K and the consistent mass matrix M, with M_ij = int N_i N_j dx, and solve
%    K Phi = lambda M Phi ([Phi, Lam] = eig(K, M)). Use the first n modes as a basis: K is
%    diagonal again, and the error decreases like n^(-5/2), as for the smooth stiffness of
%    ch06_cantilever_modes, down to the error of that mesh, about 1e-4. The curvature of every
%    such mode jumps at x = 0.4 and 0.6, as the exact one does. The difficulty was never "modes
%    against elements", but whether the basis knows where the data are rough.

if nargout == 0, clear nfail; end
end

% ------------------------------------------------------------------------------------------
function [x, w] = quadrature(nq, ng)
% Gauss-Legendre points and weights (rows) on (0,1) divided into nq equal intervals.
  [gl, wg] = vm_gauss(ng);
  X = ((0:nq-1) + (gl' + 1) / 2) / nq;
  W = repmat(wg' / 2 / nq, 1, nq);
  x = X(:)'; w = W(:)';
end

function [err, kappa, U] = galerkin(phi, d2, g)
% phi, d2: arrays (N, number of points) with the basis functions and their curvatures.
  K = (d2 .* (g.EIq .* g.wq)) * d2';
  K = (K + K') / 2;
  f = (phi * g.p) * g.wq';
  U = K \ f;
  E = -0.5 * (U' * f);                                 % energy at the minimum = -1/2 (work of the load)
  err = sqrt(max(E - g.E_exact, 0) / -g.E_exact);      % round-off can make E - E_exact slightly negative
  d = 1 ./ sqrt(diag(K));
  kappa = cond(K .* (d * d'));
end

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
  md.sg  = (sinh(mu) - sin(mu)) ./ den;
  md.smn = (exp(-mu) + cos(mu) + sin(mu)) ./ den;
end

function [phi, d2] = modes(md, N, x)
% The first N modes of the uniform cantilever and their curvatures at the points x (a row).
  m = md.mu(1:N); s = md.sg(1:N); s1 = md.smn(1:N);
  ep = s1 .* exp(m * x) / 2; em = (1 + s) .* exp(-m * x) / 2;
  c = cos(m * x); sn = sin(m * x);
  phi = ep + em - c + s .* sn;
  d2  = m.^2 .* (ep + em + c - s .* sn);
end

function [phi, d2] = hermite(Ne, x)
% Hermite cubic basis functions on Ne equal elements, and their curvatures, at the points x
% (a row); rows: displacement and rotation of the nodes 2, ..., Ne + 1 (the clamp is removed).
  h = 1 / Ne; nx = numel(x);
  e = min(floor(x / h), Ne - 1);                       % element of each point, from 0
  s = x / h - e;
  shapes = [1 - 3*s.^2 + 2*s.^3; h * (s - 2*s.^2 + s.^3); 3*s.^2 - 2*s.^3; h * (s.^3 - s.^2)];
  curv   = [(-6 + 12*s) / h^2; (-4 + 6*s) / h; (6 - 12*s) / h^2; (6*s - 2) / h];
  rows = 2 * e + (1:4)';                               % global unknown of each local shape function
  cols = repmat(1:nx, 4, 1);
  phi = full(sparse(rows(:), cols(:), shapes(:), 2 * (Ne + 1), nx));
  d2  = full(sparse(rows(:), cols(:), curv(:),   2 * (Ne + 1), nx));
  phi = phi(3:end, :); d2 = d2(3:end, :);              % drop displacement and rotation of the clamped node
end

function nfail = ch08_damage_bar()
%CH08_DAMAGE_BAR  Breaking a bar with gradient damage.
%
% MATLAB/Octave version of the notebook ch08_damage_bar.ipynb, companion to "Variational Methods
% in Computational Mechanics" (S. Vidoli), Chapter 8, Section "Damage", Example "Breaking a
% Bar".
%
% A bar of length L, fixed at x = 0, is stretched by u(L) = t L. At each load step the
% displacement u and the damage alpha minimize
%     E(u, alpha) = int ( 1/2 E0 m(alpha) (u')^2 + r alpha + r ell^2/2 (alpha')^2 ) dx,
%     m(alpha) = (1 - alpha)^2 + eta,
% under the irreversibility constraint alpha_previous <= alpha <= 1. The homogeneous response
% would reach the peak stress sigma_c = sqrt(E0 r) at t_c = sqrt(r/E0) and then soften; but it
% is unstable, and the damage localizes in a band of width 2 sqrt(2) ell, where the bar breaks
% after dissipating the toughness G_c = 4 sqrt(2)/3 r ell.
%
% Difference from the Python notebook: there the damage problem is given to the bound-
% constrained minimizer L-BFGS-B of SciPy. Its MATLAB counterpart, fmincon, needs the
% Optimization Toolbox; here the problem, a convex quadratic function with bounds, is solved by
% a projected Newton method written in the local function box_qp (about 20 lines), which also
% runs in Octave.
%
% How to use it: change the parameters below and run again (>> ch08_damage_bar).

% ---------------------------------------------------------------- PARAMETERS
E0 = 1.0; r_ = 1.0;        % Young's modulus and dissipation per unit damage: sigma_c = t_c = 1
L  = 1.0; ell = 0.05;      % length of the bar and internal length (L = 20 ell)
eta     = 1e-6;            % residual stiffness of the broken material
N       = 400;             % linear elements (h = ell/20)
defect  = 0.01;            % the section at midspan is weaker: r lower by 1% over a width of about ell
t_steps = [linspace(0, 0.98, 50), linspace(0.99, 1.2, 22)];   % imposed strain t = u(L)/L
% ---------------------------------------------------------------------------
nfail = 0;

%% 1. The two minimizations
% - Displacement, at fixed damage: a bar with the stiffness E0 m(alpha), integrated exactly with
%   two Gauss points per element, since alpha is linear and m quadratic; the end displacement
%   is eliminated.
% - Damage, at fixed displacement: a convex quadratic function of the nodal values of alpha,
%   1/2 alpha' Q alpha + c' alpha, to be minimized under the bounds alpha_previous <= alpha <= 1,
%   a discrete obstacle problem. On each element, with w = E0 (u')^2 h,
%       Q_T = w [1/3 1/6; 1/6 1/3] + (r ell^2/h) [1 -1; -1 1],   c_T = (r h - w)/2 [1; 1]:
%   the first matrix is the two-point Gauss integral of w (1 - alpha)^2/2, a mass matrix.
% - Alternate minimization: the two steps are repeated until the damage changes by less than
%   1e-6.
h  = L / N;
x  = linspace(0, L, N + 1)';
xm = 0.5 * (x(1:N) + x(2:N+1));
r  = r_ * (1 - defect * exp(-((xm - L / 2) / ell).^2));      % dissipation per unit damage, element by element
D  = sparse([1:N, 1:N], [1:N, 2:N+1], [-ones(1, N), ones(1, N)] / h, N, N + 1);   % nodal values -> element slopes
iL = (1:N)'; iR = (2:N+1)';                                   % left and right node of each element
par.E0 = E0; par.eta = eta; par.h = h; par.L = L; par.N = N; par.D = D;

dissipated = @(a) sum(0.5 * r * h .* (a(iL) + a(iR))) + sum(0.5 * r_ * ell^2 * diff(a).^2 / h);

alpha = zeros(N + 1, 1); resp = zeros(numel(t_steps), 4);
for k = 1:numel(t_steps)
  t = t_steps(k);
  alpha_prev = alpha;                                             % irreversibility: the damage of the previous step
  for it = 1:500
    u = solve_u(alpha, t, par);
    w = E0 * (diff(u) / h).^2 * h;                            % E0 (u')^2 h, element by element
    Q = sparse([iL; iR; iL; iR], [iL; iR; iR; iL], [w / 3; w / 3; w / 6; w / 6], N + 1, N + 1) ...
        + r_ * ell^2 * h * (D' * D);
    cw = 0.5 * (r * h - w);
    c = [cw; 0] + [0; cw];
    alpha_new = box_qp(Q, c, alpha_prev, ones(N + 1, 1), alpha);
    change = max(abs(alpha_new - alpha)); alpha = alpha_new;
    if change < 1e-6, break, end
  end
  u = solve_u(alpha, t, par);
  sigma = mean(stiffness(alpha, par) .* diff(u) / h);         % uniform stress
  resp(k,:) = [t, sigma, max(alpha), dissipated(alpha)];
end
Gc = 4 * sqrt(2) / 3 * r_ * ell;
peak = max(resp(:,2));
fprintf('peak stress %.4f (sigma_c = %.4f)\n', peak, sqrt(E0 * r_));
fprintf('dissipated energy at the end %.4f, toughness G_c = %.4f\n', resp(end,4), Gc);

%% 2. The response of the bar
% Left: the stress against the imposed strain. The bar is elastic up to sigma_c, and then
% breaks in one step: the elastic energy stored at the peak, sigma_c^2 L/(2 E0), is much larger
% than the toughness, and the bar cannot follow a softening branch. The dashed line is the
% homogeneous response, which is unstable and is never observed.
% Right: the damage profile against the exact one, alpha = (1 - |x - x0|/(sqrt(2) ell))^2. The
% crack itself, where alpha is about 1, occupies one or two elements; the exact profile is
% drawn split by the width of this zone.
tc = sqrt(r_ / E0); tt = linspace(tc, t_steps(end), 100);
figure;
subplot(1, 2, 1); hold on;
plot(resp(:,1), resp(:,2), 'o-', 'MarkerSize', 3);
plot(tt, sqrt(E0 * r_) * (tc ./ tt).^3, 'k--');
grid on; xlabel('t = u(L)/L'); ylabel('sigma'); legend('computed', 'homogeneous (unstable)', 'Location', 'northwest');
crack = x(alpha > 0.99);                                      % the broken elements
if isempty(crack)
  fprintf('the bar is not broken at the last step\n');
  band = 0; wc = 0; profile_dev = NaN;
else
  x0 = mean(crack); wc = max(crack) - min(crack);
  s_ = max(abs(x - x0) - wc / 2, 0);                          % distance from the crack
  prof = (s_ < sqrt(2) * ell) .* (1 - s_ / (sqrt(2) * ell)).^2;
  subplot(1, 2, 2); hold on;
  plot((x - x0) / ell, alpha, 'o', 'MarkerSize', 3);
  plot((x - x0) / ell, prof, 'k-');
  grid on; xlim([-3, 3]); xlabel('(x - x_0)/ell'); ylabel('alpha');
  legend('computed', 'exact profile, split by the crack', 'Location', 'northeast');
  damaged = x(alpha > 1e-3);
  band = max(damaged) - min(damaged); profile_dev = max(abs(alpha - prof));
  fprintf('width of the damaged band %.4f, exact 2 sqrt(2) ell = %.4f\n', band, 2 * sqrt(2) * ell);
  fprintf('the crack occupies %d element(s); largest difference from the exact profile %.4f\n', round(wc / h), profile_dev);
end

%% Checks against the Python notebook
% The minimizer of the damage problem is unique, but the path of the alternate minimization
% depends slightly on the solver: the tolerances are those of an unstable event, not of
% round-off.
fprintf('checks:\n');
if isequal([E0, r_, L, ell, eta, N, defect], [1, 1, 1, 0.05, 1e-6, 400, 0.01]) && numel(t_steps) == 72
  nfail = nfail + vm_check('peak stress (0.9900)', peak, 0.9900, 2e-3, 'abs');
  nfail = nfail + vm_check('dissipated energy at the end (0.0987)', resp(end,4), 0.0987, 2e-2);
  nfail = nfail + vm_check('width of the damaged band (0.1400)', band, 0.1400, 2.1 * h, 'abs');
  nfail = nfail + vm_check('elements occupied by the crack (2)', round(wc / h), 2, 1, 'abs');
  nfail = nfail + vm_check('distance from the exact profile (0.0021)', profile_dev, 0, 1e-2, 'abs');
else
  fprintf('  parameters changed: no reference values\n');
end

% Things to try
% 1. Set defect = 0. The homogeneous state is unstable, but it is a stationary point, and an
%    algorithm that only goes downhill does not leave it by itself: the bar first damages
%    everywhere, then breaks. How much more energy does it dissipate?
% 2. Refine the mesh, N = 800: how do the width of the band and the dissipated energy approach
%    the exact values?
% 3. Shorten the bar to L = 0.1 (two internal lengths): the elastic energy at the peak is now
%    smaller than the toughness. Does the bar still break in one step?
% 4. Remove the gradient term (ell = 1e-4 with N = 400): the band is one element wide. Halve
%    the mesh size and watch the dissipated energy.

if nargout == 0, clear nfail; end
end

% ------------------------------------------------------------------------------------------
function k = stiffness(alpha, par)
% Element mean of E0 m(alpha), exact: alpha is linear, m quadratic, two Gauss points.
  g = 0.5 / sqrt(3); N = par.N;
  m = @(a) (1 - a).^2 + par.eta;
  aL = alpha(1:N); aR = alpha(2:N+1);
  k = par.E0 * 0.5 * (m((0.5 + g) * aL + (0.5 - g) * aR) + m((0.5 - g) * aL + (0.5 + g) * aR));
end

function u = solve_u(alpha, t, par)
% Displacement of the bar with the stiffness E0 m(alpha), u(0) = 0, u(L) = t L.
  N = par.N;
  K = par.D' * spdiags(par.h * stiffness(alpha, par), 0, N, N) * par.D;
  u = zeros(N + 1, 1); u(N + 1) = t * par.L;
  free = 2:N;
  u(free) = K(free, free) \ (-K(free, N + 1) * u(N + 1));
end

function a = box_qp(Q, c, lb, ub, a)
% Minimize 1/2 a'Qa + c'a under lb <= a <= ub (Q symmetric positive definite, sparse), starting
% from a, by the projected Newton method (Bertsekas, 1982). At each iteration the unknowns that
% sit on a bound and are pushed against it by the gradient are held there (the active set); a
% Newton step, exact for a quadratic function, is taken on the others, and the result is
% projected back on the bounds, halving the step until the function decreases enough.
  proj = @(z) min(max(z, lb), ub);
  a = proj(a);
  for it = 1:200
    g = Q * a + c;
    pg = a - proj(a - g);                              % projected gradient: zero at the minimum
    if norm(pg, inf) < 1e-11, break, end
    e = min(1e-3, norm(pg));
    act = (a <= lb + e & g > 0) | (a >= ub - e & g < 0);
    d = -g;                                            % steepest descent on the active set ...
    if any(~act)
      d(~act) = -(Q(~act, ~act) \ g(~act));            % ... Newton on the free unknowns
    end
    s = 1;
    while true
      an = proj(a + s * d); dl = an - a; gd = g' * dl;
      % decrease of the function, g'dl + dl'Q dl/2: exact for a quadratic, and free of round-off
      if gd + 0.5 * (dl' * (Q * dl)) <= 1e-4 * gd || s < 1e-10, break, end
      s = s / 2;
    end
    a = an;
  end
end

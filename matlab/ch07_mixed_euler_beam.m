function nfail = ch07_mixed_euler_beam()
%CH07_MIXED_EULER_BEAM  The Euler cantilever, displacement and mixed: two mirror images.
%
% MATLAB/Octave version of the notebook ch07_mixed_euler_beam.ipynb, companion to "Variational
% Methods in Computational Mechanics" (S. Vidoli), Chapter 7, Section "From Penalty to Lagrange
% Multiplier", Example "Three Mixed Formulations of the Euler Beam".
%
% A cantilever of unit length, EI = 1, clamped at x = 0, under a uniform load p = 1. We solve it
% twice:
% - displacement formulation, min_w int (1/2 (w'')^2 - p w), with cubic Hermite elements;
% - second mixed form, min_w max_m int (-m' w' - 1/2 m^2 - p w) with w(0) = 0, m(1) = 0, with
%   linear elements for both w and the bending moment m.
% The exact solution is w = x^2 (6 - 4x + x^2)/24, m = w'' = (1 - x)^2/2.
%
% How to use it: change the parameter below and run again (>> ch07_mixed_euler_beam).

% ---------------------------------------------------------------- PARAMETERS
N = 4;           % number of elements
% ---------------------------------------------------------------------------
nfail = 0;

x = linspace(0, 1, N + 1)'; h = 1 / N;
w_ex = @(s) s.^2 .* (6 - 4*s + s.^2) / 24;
m_ex = @(s) (1 - s).^2 / 2;

%% 1. Hermite elements
% Unknowns: deflection and rotation at the nodes. The bending moment w_h'' is linear on each
% element, and jumps at the nodes.
Ke = [12, 6*h, -12, 6*h; 6*h, 4*h^2, -6*h, 2*h^2; -12, -6*h, 12, -6*h; 6*h, 2*h^2, -6*h, 4*h^2] / h^3;
fe = h * [0.5; h/12; 0.5; -h/12];
K = zeros(2*N + 2); f = zeros(2*N + 2, 1);
for e = 1:N
  d = 2*e - 1 : 2*e + 2;
  K(d, d) = K(d, d) + Ke; f(d) = f(d) + fe;
end
U = [0; 0; K(3:end, 3:end) \ f(3:end)];
wH = U(1:2:end);
% moment at the two ends of each element: w'' of the Hermite cubic
mH = zeros(N, 2);
for e = 1:N
  d = 2*e - 1 : 2*e + 2;
  mH(e, 1) = ([-6, -4*h, 6, -2*h] / h^2) * U(d);
  mH(e, 2) = ([ 6,  2*h, -6, 4*h] / h^2) * U(d);
end

%% 2. Mixed form, linear w and m
% The stationarity conditions give the symmetric, indefinite system
%     [ 0   B  ] [w]   [f]
%     [ B' -M  ] [m] = [0],
% with B = -S the stiffness matrix of linear elements (rows: w, columns: m) and M their mass
% matrix.
I = eye(N + 1); up = diag(ones(N, 1), 1); lo = diag(ones(N, 1), -1);
S = (2*I - up - lo) / h;        S(1, 1) = 1 / h; S(N+1, N+1) = 1 / h;
Mm = h / 6 * (4*I + up + lo);   Mm(1, 1) = h / 3; Mm(N+1, N+1) = h / 3;
fl = h * ones(N + 1, 1); fl([1, N+1]) = h / 2;
iw = 2:N+1; im = 1:N;                                % w(0) = 0, m(1) = 0
B = -S(iw, im);
A = [zeros(N), B; B', -Mm(im, im)];
V = A \ [fl(iw); zeros(N, 1)];
wM = [0; V(1:N)]; mM = [V(N+1:end); 0];

err_wH = max(abs(wH - w_ex(x))); err_wM = max(abs(wM - w_ex(x)));
err_mH = max(max(abs(mH - [m_ex(x(1:N)), m_ex(x(2:N+1))])));
err_mM = max(abs(mM - m_ex(x)));
fprintf('                    displacement (Hermite)     mixed (linear w, m)\n');
fprintf('max nodal error w : %.2e                  %.2e   (h^2/24 = %.2e)\n', err_wH, err_wM, h^2 / 24);
fprintf('max nodal error m : %.2e   (h^2/12 = %.2e)    %.2e\n', err_mH, h^2 / 12, err_mM);
% Each method is exact where the other one errs. Hermite elements give exact nodal
% displacements, and moments off by h^2/12 at the nodes; the mixed form gives exact nodal
% moments, and displacements off by h^2 x^2/24: the deflection of the cantilever under a
% UNIFORM extra moment h^2/12.

s = linspace(0, 1, 401);
figure;
subplot(1, 2, 1); hold on;
for e = 1:N
  se = linspace(x(e), x(e+1), 41);
  hH = plot(se, mH(e,1) + (mH(e,2) - mH(e,1)) * (se - x(e)) / h - m_ex(se), 'r', 'LineWidth', 2);
end
hM = plot(s, interp1(x, mM, s) - m_ex(s), 'b');
plot(x, mM - m_ex(x), 'bo', 'MarkerSize', 4);
hL = plot([0 1], -h^2 / 12 * [1 1], 'k:');
grid on; xlabel('x'); title('error of the bending moment');
legend([hH, hM, hL], 'Hermite', 'mixed, linear m', '-h^2/12', 'Location', 'east');
subplot(1, 2, 2); hold on;
plot(x, wH - w_ex(x), 'ro-', 'MarkerSize', 4);
plot(x, wM - w_ex(x), 'bo-', 'MarkerSize', 4);
plot(s, h^2 * s.^2 / 24, 'k:');
grid on; xlabel('x'); title('nodal error of the deflection');
legend('Hermite', 'mixed', 'h^2 x^2/24', 'Location', 'northwest');

%% Checks against the Python notebook (exact identities: they hold for every N)
fprintf('checks:\n');
nfail = nfail + vm_check('Hermite: exact nodal displacements', err_wH, 0, 1e-12, 'abs');
nfail = nfail + vm_check('Hermite: nodal moments off by h^2/12', err_mH, h^2 / 12, 1e-8);
nfail = nfail + vm_check('mixed: nodal displacements off by h^2/24', err_wM, h^2 / 24, 5e-3);
nfail = nfail + vm_check('mixed: exact nodal moments', err_mM, 0, 1e-12, 'abs');

% Things to try
% 1. Double N a few times: both errors fall like h^2, and both keep their shape.
% 2. Replace the uniform load with a force at the tip (fl(:) = 0; fl(N+1) = 1, and in Hermite
%    f(:) = 0; f(end-1) = 1; the exact moment is 1 - x, the deflection x^2 (3 - x)/6). Now the
%    moment is linear: what happens to the errors of both methods?
% 3. Write the third mixed form of the example, int (m'' w - 1/2 m^2 - p w): which elements does
%    it need for m?

if nargout == 0, clear nfail; end
end

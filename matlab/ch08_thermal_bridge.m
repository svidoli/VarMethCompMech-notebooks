function nfail = ch08_thermal_bridge()
%CH08_THERMAL_BRIDGE  Heat flow through a wall with a thermal bridge: linear temperatures
% against Raviart-Thomas fluxes.
%
% MATLAB/Octave version of the notebook ch08_thermal_bridge.ipynb, companion to "Variational
% Methods in Computational Mechanics" (S. Vidoli), Chapter 8, Section "Heat Flow Through a Wall
% with a Thermal Bridge", Example "An Insert Through the Insulation".
%
% A wall of insulation (conductivity k, thickness 1) is crossed from its inner face by
% conducting inserts (conductivity k_b), repeated with period 1. The inner face is at
% theta = 1, the outer one at theta = 0, and by symmetry we compute on the half cell
% Omega = (0,1) x (0,1/2), with the insert (0, xb) x (0, yb) and no heat flow across y = 0 and
% y = 1/2.
%
% * Primal: the temperature minimizes E(theta) = 1/2 int k |grad theta|^2; linear triangles (P1).
% * Mixed: the flux q and the temperature solve
%       int q.r/k - int theta div(r) = -int_{x=0} r.n,     int s div(q) = 0;
%   Raviart-Thomas fluxes (one unknown per edge, the flux through it) and constant temperatures.
%
% The heat flow Q (per unit depth) is bracketed: Q_RT <= Q <= Q_P1.
%
% How to use it: change the parameters below and run again (>> ch08_thermal_bridge).

% ---------------------------------------------------------------- PARAMETERS
k_ins = 1.0; k_b = 100.0;   % conductivity of the insulation and of the insert
xb = 0.6; yb = 0.1;         % the insert occupies (0, xb) x (0, yb)
H      = 0.5;               % height of the half cell
n_plot = 40;                % elements per unit length, for the plots
n_conv = [10 20 40 80];     % meshes of the convergence study
% ---------------------------------------------------------------------------
nfail = 0;
par.k_ins = k_ins; par.k_b = k_b; par.xb = xb; par.yb = yb; par.H = H;

%% Mesh and the two solvers
% Structured mesh: squares cut by a diagonal, with nodes on the faces of the insert. See the
% local functions make_mesh, solve_p1 and solve_rt at the end of the file.

%% Two-sided bounds on the heat loss
% Without the insert the half cell loses Q = k H = 0.5.
fprintf(' n  triangles   Q_RT     Q_P1     gap    max|div q_h|\n');
cv = zeros(numel(n_conv), 3);
for i = 1:numel(n_conv)
  [P, T, k] = make_mesh(n_conv(i), par);
  [~, Q1] = solve_p1(P, T, k);
  r = solve_rt(P, T, k);
  cv(i,:) = [r.Q, Q1, r.div];
  fprintf('%3d %8d   %.4f   %.4f   %.4f   %.1e\n', n_conv(i), size(T, 1), r.Q, Q1, Q1 - r.Q, r.div);
end

%% Isotherms and flux
% Isotherms of the P1 solution and the direction of the Raviart-Thomas flux (arrows of equal
% length).
[P, T, k] = make_mesh(n_plot, par);
th = solve_p1(P, T, k);
r = solve_rt(P, T, k);
figure; hold on;
fill([0 xb xb 0], [0 0 yb yb], [0.85 0.85 0.85], 'EdgeColor', 'none');
[sx, sy] = vm_tricontour(P, T, th, 0.1:0.1:0.9);
plot(sx, sy, 'b', 'LineWidth', 0.8);
[px, py] = ndgrid(linspace(0.025, 0.975, 20), linspace(0.025, H - 0.025, 10));
pts = [px(:), py(:)]; Qv = zeros(size(pts));
for i = 1:size(pts, 1)
  Qv(i,:) = rt_value(P, T, r, find_triangle(P, T, pts(i,:)), pts(i,:));
end
Qv = Qv ./ sqrt(sum(Qv.^2, 2));
quiver(pts(:,1), pts(:,2), Qv(:,1), Qv(:,2), 0.5, 'k');
axis equal; xlim([0 1]); ylim([0 H]); xlabel('x'); ylabel('y');
title(sprintf('isotherms (0.1, ..., 0.9) and flux direction, n = %d', n_plot));

%% What the normal continuity buys
% The normal flux q_y across the top face y = yb of the insert: linear elements give one value
% in the insert and another in the insulation, Raviart-Thomas elements one value on both sides.
rows = face_flux(20, par);
figure; hold on;
xe = [rows(:,1) - rows(:,2) / 2; xb];
stairs(xe, [rows(:,3); rows(end,3)], 'r-');
stairs(xe, [rows(:,4); rows(end,4)], 'm--');
stairs(xe, [rows(:,5); rows(end,5)], 'b-');
grid on; xlabel('x along the top face of the insert'); ylabel('q_y');
legend('P1, from the insert', 'P1, from the insulation', 'Raviart-Thomas', 'Location', 'northwest');
n_face = [20 40 80]; face = zeros(3, 3);
for i = 1:3
  rows = face_flux(n_face(i), par);
  face(i,:) = sum(rows(:,2) .* rows(:,3:5), 1);
  fprintf('n = %d: heat through the top face, P1 %.4f (insert side) / %.4f (insulation side), RT %.4f\n', ...
          n_face(i), face(i,:));
end

%% Checks against the Python notebook
fprintf('checks:\n');
nfail = nfail + vm_check('Raviart-Thomas: div q_h = 0 in every element', max(cv(:,3)), 0, 1e-11, 'abs');
nfail = nfail + vm_check('bounds: Q_RT < Q_P1', double(all(cv(:,1) < cv(:,2))), 1, 0, 'abs');
if isequal([k_ins, k_b, xb, yb, H], [1, 100, 0.6, 0.1, 0.5]) && isequal(n_conv, [10 20 40 80])
  nfail = nfail + vm_check('Q_RT, n = 10, 20, 40, 80', cv(:,1), [0.9117 0.9248 0.9306 0.9329], 1e-4, 'abs');
  nfail = nfail + vm_check('Q_P1, n = 10, 20, 40, 80', cv(:,2), [0.9573 0.9437 0.9381 0.9359], 1e-4, 'abs');
  ref = [0.2883 0.4442 0.4504; 0.3653 0.4502 0.4526; 0.4077 0.4526 0.4534];
  nfail = nfail + vm_check('heat through the top face of the insert', face, ref, 1e-4, 'abs');
else
  fprintf('  parameters changed: no reference values\n');
end

% Things to try
% 1. Lower the contrast, k_b = 2: the two P1 fluxes on the face of the insert get closer. Why?
% 2. Let the insert cross the whole wall, xb = 1: the temperature is 1 - x everywhere and the
%    problem is one-dimensional. What do the two bounds give?
% 3. Raise the contrast to k_b = 1000: how do the bounds and their gap change?
% 4. Check the balance of heat of the linear elements: compute the heat entering at x = 0 and
%    leaving at x = 1 from the element fluxes q1 (third output of solve_p1). Do they agree? And
%    for the Raviart-Thomas flux (r.Q, r.Qout)?

if nargout == 0, clear nfail; end
end

% ------------------------------------------------------------------------------------------
function [P, T, k] = make_mesh(n, par)
% Nodes P, triangles T and conductivity k of each triangle; about n elements per unit length.
  xb = par.xb; yb = par.yb; H = par.H;
  xs = [linspace(0, xb, max(1, round(n * xb)) + 1), linspace(xb, 1, max(1, round(n * (1 - xb))) + 1)];
  ys = [linspace(0, yb, max(2, round(n * yb)) + 1), linspace(yb, H, max(1, round(n * (H - yb))) + 1)];
  xs = unique(round(xs * 1e12) / 1e12); ys = unique(round(ys * 1e12) / 1e12);
  nx = numel(xs); ny = numel(ys);
  [Xg, Yg] = ndgrid(xs, ys);
  P = [reshape(Xg', [], 1), reshape(Yg', [], 1)];      % node (i, j) has the number (i - 1) ny + j
  [I, J] = ndgrid(1:nx-1, 1:ny-1);
  a = (I(:) - 1) * ny + J(:); b = a + ny; c = b + 1; d = a + 1;
  T = [a, b, c; a, c, d];
  cen = (P(T(:,1),:) + P(T(:,2),:) + P(T(:,3),:)) / 3;
  k = par.k_ins * ones(size(T, 1), 1);
  k(cen(:,1) < xb & cen(:,2) < yb) = par.k_b;
end

function [th, Q, q] = solve_p1(P, T, k)
% Linear triangles: temperature at the nodes, Q_P1 = int k |grad theta_h|^2, and the flux
% q = -k grad(theta_h), constant on each triangle.
  [K, Gx, Gy] = vm_p1(P, T, k);
  np = size(P, 1);
  left = abs(P(:,1)) < 1e-9; fixed = left | abs(P(:,1) - 1) < 1e-9; free = ~fixed;
  th = zeros(np, 1); th(left) = 1;
  th(free) = K(free, free) \ (-K(free, fixed) * th(fixed));
  Q = th' * (K * th);
  q = -k .* [sum(Gx .* th(T), 2), sum(Gy .* th(T), 2)];
end

function r = solve_rt(P, T, k)
% Raviart-Thomas fluxes (one unknown per edge, the flux through it) and constant temperatures.
  nt = size(T, 1);
  % edges: local edge a of a triangle is opposite to its vertex a
  allE = sort([T(:, [2 3]); T(:, [3 1]); T(:, [1 2])], 2);
  [ed, ~, ic] = unique(allE, 'rows');
  TE = reshape(ic, nt, 3); ne = size(ed, 1);          % TE(t, a): global number of the edge a of t
  mid = (P(ed(:,1),:) + P(ed(:,2),:)) / 2;
  tg = P(ed(:,2),:) - P(ed(:,1),:); L = sqrt(sum(tg.^2, 2));
  nrm = [tg(:,2), -tg(:,1)] ./ L;                     % a unit normal to each edge
  bnd = accumarray(TE(:), 1, [ne, 1]) == 1;           % boundary edges belong to one triangle
  X1 = P(T(:,1),:); X2 = P(T(:,2),:); X3 = P(T(:,3),:);
  cen = (X1 + X2 + X3) / 3;
  A = abs((X2(:,1) - X1(:,1)) .* (X3(:,2) - X1(:,2)) - (X2(:,2) - X1(:,2)) .* (X3(:,1) - X1(:,1))) / 2;
  SG = zeros(nt, 3);                                  % SG(t, a) = +1 if the normal of edge a leaves t
  for a = 1:3
    e = TE(:, a);
    s = sum(nrm(e,:) .* (mid(e,:) - cen), 2);
    flip = bnd(e) & s < 0;                            % outer normal on the boundary
    nrm(e(flip),:) = -nrm(e(flip),:); s(flip) = -s(flip);
    SG(:, a) = 2 * (s > 0) - 1;
  end
  % shape function of edge a on the triangle t: N_a(x) = SG(t,a) (x - X_a)/(2|T|).
  % mass matrix int N_a.N_b/k with the edge midpoints as quadrature points: exact for quadratics
  Xv = {X1, X2, X3};
  mp = {(X2 + X3) / 2, (X3 + X1) / 2, (X1 + X2) / 2};
  Am = sparse(ne, ne);
  for a = 1:3
    for b = 1:3
      v = zeros(nt, 1);
      for m = 1:3
        v = v + sum((mp{m} - Xv{a}) .* (mp{m} - Xv{b}), 2);
      end
      v = SG(:, a) .* SG(:, b) .* v ./ (4 * A.^2) .* (A / 3) ./ k;
      Am = Am + sparse(TE(:, a), TE(:, b), v, ne, ne);
    end
  end
  B = sparse(repmat((1:nt)', 3, 1), TE(:), SG(:), nt, ne);    % int_{T_e} div N_E = +-1
  left = bnd & abs(mid(:,1)) < 1e-9; right = bnd & abs(mid(:,1) - 1) < 1e-9;
  keep = find(~(bnd & ~left & ~right));               % drop the edges on the symmetry lines (no flux)
  F = zeros(ne, 1); F(left) = -1.0;                   % -int_{x=0} theta N.n, with theta = 1
  nk = numel(keep);
  S = [Am(keep, keep), -B(:, keep)'; -B(:, keep), sparse(nt, nt)];
  sol = S \ [F(keep); zeros(nt, 1)];
  q = zeros(ne, 1); q(keep) = sol(1:nk);
  r.q = q; r.theta = sol(nk+1:end); r.Q = -sum(q(left)); r.Qout = sum(q(right));
  r.TE = TE; r.SG = SG; r.edges = ed; r.nrm = nrm; r.mid = mid; r.L = L;
  r.div = full(max(abs(B * q)));
end

function v = rt_value(P, T, r, t, x)
% The Raviart-Thomas flux of the triangle t at the point x (a row).
  X = P(T(t,:), :);
  A = abs(det([X(2,:) - X(1,:); X(3,:) - X(1,:)])) / 2;
  v = [0, 0];
  for a = 1:3
    v = v + r.q(r.TE(t, a)) * r.SG(t, a) * (x - X(a,:)) / (2 * A);
  end
end

function t = find_triangle(P, T, x)
% The triangle that contains the point x, from its barycentric coordinates in every triangle.
  X1 = P(T(:,1),:); d2 = P(T(:,2),:) - X1; d3 = P(T(:,3),:) - X1;
  dJ = d2(:,1) .* d3(:,2) - d2(:,2) .* d3(:,1);
  z2 = ((x(1) - X1(:,1)) .* d3(:,2) - (x(2) - X1(:,2)) .* d3(:,1)) ./ dJ;
  z3 = (d2(:,1) .* (x(2) - X1(:,2)) - d2(:,2) .* (x(1) - X1(:,1))) ./ dJ;
  t = find(z2 >= -1e-12 & z3 >= -1e-12 & z2 + z3 <= 1 + 1e-12, 1);
end

function rows = face_flux(n, par)
% Normal flux across the top face of the insert, edge by edge: abscissa of the midpoint, length,
% q_y of the P1 solution below and above, q_y of the Raviart-Thomas solution.
  [P, T, k] = make_mesh(n, par);
  [~, ~, q1] = solve_p1(P, T, k);
  r = solve_rt(P, T, k);
  cy = (P(T(:,1),2) + P(T(:,2),2) + P(T(:,3),2)) / 3;
  edges = find(abs(r.mid(:,2) - par.yb) < 1e-9 & r.mid(:,1) < par.xb);
  rows = zeros(numel(edges), 5);
  for i = 1:numel(edges)
    e = edges(i);
    ts = find(any(r.TE == e, 2));                     % the two triangles that share the edge
    below = ts(cy(ts) < par.yb); above = ts(cy(ts) > par.yb);
    rows(i,:) = [r.mid(e,1), r.L(e), q1(below(1),2), q1(above(1),2), sign(r.nrm(e,2)) * r.q(e) / r.L(e)];
  end
  rows = sortrows(rows);
end

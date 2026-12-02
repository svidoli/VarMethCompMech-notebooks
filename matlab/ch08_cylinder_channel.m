function nfail = ch08_cylinder_channel()
%CH08_CYLINDER_CHANNEL  Potential flow past a cylinder in a channel: two primal problems.
%
% MATLAB/Octave version of the notebook ch08_cylinder_channel.ipynb, companion to "Variational
% Methods in Computational Mechanics" (S. Vidoli), Chapter 8, Section "Potential Flow Past a
% Cylinder in a Channel".
%
% An inviscid, incompressible fluid flows with mean velocity U along a channel of width 2H past
% a cylinder of radius a on its axis. The flow is irrotational, v = grad(phi), and by symmetry
% we compute on the quarter domain Omega+ = {0 < x < L, 0 < y < H, x^2 + y^2 > a^2}. The
% velocity potential minimizes
%     E+(phi) = 1/2 int |grad phi|^2 dx - U int_0^H phi(L, y) dy,   phi = 0 on x = 0,
% and every other boundary condition (walls, axis, cylinder, outlet) is natural.
%
% The same flow can be described by the stream function psi, with v_x = d(psi)/dy,
% v_y = -d(psi)/dx. Any such field is divergence-free; the flow is irrotational when psi is
% harmonic, and psi minimizes
%     T(psi) = 1/2 int |grad psi|^2 dx,
%     psi = 0 on the axis and on the cylinder, psi = U H on the wall, psi = U y at the outlet:
% among all divergence-free fields carrying the given flux, the irrotational one has the least
% kinetic energy (Kelvin's theorem). Now the walls give ESSENTIAL conditions and the symmetry
% line x = 0 a natural one: the roles are exchanged.
%
% Both are ordinary minimum problems with the same stiffness matrix, and together they bracket
% the kinetic energy T = 1/2 int |v|^2 (per unit density):  -E+(phi_h) <= T <= T(psi_h).
%
% How to use it: change the parameters below and run again (>> ch08_cylinder_channel).

% ---------------------------------------------------------------- PARAMETERS
U = 1.0; H = 1.0;             % mean velocity and half-width of the channel
L         = 6.0;              % length of the quarter domain (outlet at x = L)
blockages = [0.05 0.25 0.5];  % a/H, radius of the cylinder over half-width
n_plot    = 32;               % element sides along the quarter circle, for the plots (even)
n_conv    = [8 16 32 64];     % meshes of the convergence study
a_conv    = 0.5;              % blockage of the convergence study
% ---------------------------------------------------------------------------
nfail = 0;
par.U = U; par.H = H; par.L = L; par.grade = 1.6;   % grade: nodes denser towards the cylinder

%% 1. Mesh, stiffness matrix, the two solutions
% A structured mesh of linear triangles: near the cylinder, rays from the centre join the
% quarter circle to the square [0,H]^2, with nodes graded towards the cylinder; downstream, a
% rectangular grid. Nothing in the finite element code depends on the mesh being structured.
%
% How the code works.
% - Element matrix and assembly (vm_p1.m), as in the book, Section "Implementation" of Chapter
%   6. The affine map x = x_1 + J_e xi sends the reference triangle (0,0), (1,0), (0,1) to the
%   element; the gradients of the hats are J_e^{-T} times the reference ones, constant, and the
%   area is |det J_e|/2, so K_e,ij = |det J_e|/2 grad(phi_i).grad(phi_j), with no quadrature.
%   Each triangle contributes nine entries; sparse(I, J, V) adds up the entries with the same
%   position, and that sum is the assembly.
% - Load. On an outlet segment of length h, U int phi_h dy = U h (phi_k + phi_(k+1))/2 exactly:
%   each segment gives U h/2 to each of its two nodes.
% - Essential conditions (solve_dirichlet). The fixed nodes are removed, not penalized:
%   K_ff u_f = f_f - K_fc u_c, solved with a sparse direct solver. The same function serves the
%   potential (phi = 0 on x = 0) and the stream function (prescribed values on axis, cylinder,
%   wall and outlet).
% - Speed on the cylinder. There d(phi)/dn = 0, so |v| is the derivative of the nodal values of
%   phi along the arc (second-order differences), much more accurate than the element gradients.
nb = numel(blockages); sols = cell(nb, 1); top = zeros(1, nb);
for k = 1:nb
  sols{k} = solve_flow(blockages(k) * H, n_plot, par);
  top(k) = abs(sols{k}.vt(end)) / U;
  fprintf('a/H = %4.2f: %d nodes,  top speed |v|/U = %.3f,  min Cp = %.2f\n', ...
          blockages(k), sols{k}.N, top(k), 1 - top(k)^2);
end

%% 2. Speed and streamlines
% The colours give the speed |v_h|/U, from the nodal averages of the element gradients of
% phi_h; the blue lines are the streamlines psi_h = const, the paths of the fluid particles.
% The fluid stops at the two stagnation points (white) and is fastest in the gap between
% cylinder and wall. The quarter domain is reflected to show the whole cylinder; the reflection
% uses the symmetry of the problem, it is not computed.
cm = [linspace(1, 0.94, 64)', linspace(1, 0.51, 64)', linspace(1, 0.31, 64)'];   % white to orange
levels = linspace(-U * H, U * H, 17); levels = levels(2:end-1);
tc = linspace(0, 2 * pi, 200);
figure;
for k = 1:nb
  s = sols{k}; n1 = size(s.X, 1);
  Xm = []; Tm = []; Qm = []; Sm = []; sg = [1 1; -1 1; 1 -1; -1 -1];
  for q = 1:4                                         % psi is odd in y, the speed is even
    Tm = [Tm; s.T + n1 * (q - 1)]; Xm = [Xm; s.X .* sg(q,:)]; %#ok<AGROW>
    Qm = [Qm; sg(q,2) * s.psi]; Sm = [Sm; s.speed]; %#ok<AGROW>
  end
  subplot(nb, 1, k); hold on;
  patch('Faces', Tm, 'Vertices', Xm, 'FaceVertexCData', Sm / U, 'FaceColor', 'interp', 'EdgeColor', 'none');
  colormap(cm); caxis([0 3]); colorbar;
  [sx, sy] = vm_tricontour(Xm, Tm, Qm, levels);
  plot(sx, sy, 'b', 'LineWidth', 0.8);
  fill(blockages(k) * H * cos(tc), blockages(k) * H * sin(tc), [0.8 0.8 0.8]);
  axis equal; xlim([-3 * H, 3 * H]); ylim([-H, H]);
  title(sprintf('a/H = %g: speed |v_h|/U and streamlines', blockages(k)));
end

%% 3. Pressure on the cylinder
% Bernoulli's theorem gives the pressure coefficient Cp = 1 - |v|^2/U^2. The angle theta is
% measured from the rear stagnation point; by the symmetry of the problem the front half is the
% mirror image, and the drag vanishes (d'Alembert's paradox).
tt = linspace(0, pi / 2, 200);
figure; hold on; leg = {'unbounded, 1 - 4 sin^2(theta)'};
plot(tt * 180 / pi, 1 - 4 * sin(tt).^2, 'k--');
for k = 1:nb
  plot(sols{k}.th * 180 / pi, 1 - (sols{k}.vt / U).^2);
  leg{end+1} = sprintf('a/H = %g', blockages(k)); %#ok<AGROW>
end
grid on; xlabel('theta (degrees, from the rear stagnation point)'); ylabel('C_p');
legend(leg, 'Location', 'southwest');
% The smallest cylinder follows the unbounded solution. As the cylinder fills the channel, the
% fluid must pass through a narrower gap and accelerates: the suction at the top deepens, while
% the stagnation point keeps Cp = 1.

%% 4. Convergence, and two-sided bounds on the kinetic energy
% The minimum of E+ is -T, and E+(phi_h) - E+(phi) = 1/2 |phi - phi_h|_a^2 >= 0: the potential
% underestimates the kinetic energy. The stream function minimizes T itself, and overestimates
% it. The gap between the two bounds is a computable error estimate.
fprintf('   n   nodes   top speed   -E(phi_h)    T(psi_h)       gap\n');
rows = zeros(numel(n_conv), 4);
for i = 1:numel(n_conv)
  s = solve_flow(a_conv * H, n_conv(i), par);
  rows(i,:) = [n_conv(i), abs(s.vt(end)), -s.E, s.Tpsi];
  fprintf('%4d %7d   %9.4f   %9.5f   %9.5f   %.2e\n', n_conv(i), s.N, rows(i,2), -s.E, s.Tpsi, s.Tpsi + s.E);
end
figure;
semilogx(rows(:,1), rows(:,3), 'o-', rows(:,1), rows(:,4), 's-'); grid on;
xlabel('n (element sides on the quarter circle)'); ylabel('kinetic energy T/rho');
legend('-E_+(phi_h), from below', 'T(psi_h), from above', 'Location', 'east');
% Halving the mesh size divides the gap by about four: both energies converge like h^2, the
% square of the energy-norm error. (Strictly, the bounds hold for the meshed domain, where the
% circle is an inscribed polygon; the two problems are solved on the same mesh, so the bracket
% is consistent.)

%% Checks against the Python notebook
fprintf('checks:\n');
nfail = nfail + vm_check('the two energies bracket T: gap > 0', double(all(rows(:,4) > rows(:,3))), 1, 0, 'abs');
if isequal([U, H, L, n_plot, a_conv], [1, 1, 6, 32, 0.5]) && isequal(blockages, [0.05 0.25 0.5]) && isequal(n_conv, [8 16 32 64])
  nfail = nfail + vm_check('number of nodes, n = 32 (2449)', sols{1}.N, 2449, 0, 'abs');
  nfail = nfail + vm_check('top speed for a/H = 0.05, 0.25, 0.5', top, [1.997 2.111 2.590], 5e-4);
  nfail = nfail + vm_check('convergence: top speed', rows(:,2), [2.5916 2.5900 2.5896 2.5895], 5e-5);
  nfail = nfail + vm_check('convergence: -E(phi_h)', rows(:,3), [3.24093 3.24561 3.24683 3.24714], 5e-6);
  nfail = nfail + vm_check('convergence: T(psi_h)', rows(:,4), [3.24889 3.24766 3.24735 3.24727], 5e-6);
else
  fprintf('  parameters changed: no reference values\n');
end

% Things to try
% 1. Move the outlet closer, L = 2.0: does the top speed change? How far downstream does the
%    cylinder make itself felt?
% 2. Try blockages = [0.8 0.9]: the gap between cylinder and wall becomes a nozzle. Compare the
%    top speed with the one-dimensional estimate U H/(H - a) from mass conservation.
% 3. Set n_plot = 8 and look at Cp: where on the cylinder is the coarse mesh worst?
% 4. Remove the grading of the mesh (par.grade = 1.0): how does the gap between the two bounds
%    react?
% 5. Add the equipotentials phi_h = const to the plot of Section 2 (vm_tricontour on the
%    mirrored potential, odd in x): they cross the streamlines at right angles, and far from
%    the cylinder they become vertical lines.

if nargout == 0, clear nfail; end
end

% ------------------------------------------------------------------------------------------
function [X, T, th, nd] = make_mesh(a, n, par)
% Mesh of the quarter domain: n element sides along the quarter circle (n even).
  H = par.H; L = par.L; m = n / 2 + 1;
  th = linspace(0, pi / 2, n + 1);
  t  = linspace(0, 1, n + 1).^par.grade;
  far = th > pi / 4;                                  % rays that end on the wall y = H
  ox = H * ones(1, n + 1); ox(far) = H ./ tan(th(far)); ox(end) = 0;
  oy = H * tan(th);        oy(far) = H;
  cx = a * cos(th); cy = a * sin(th); cx(end) = 0;
  Xa = (1 - t') * cx + t' * ox;                       % (ring j, ray i): from the circle to the square
  Ya = (1 - t') * cy + t' * oy;
  A = reshape(1:(n + 1)^2, n + 1, n + 1)';            % A(j, i): node on ring j and ray i
  yR = Ya(n + 1, 1:m);                                % nodes on the line x = H
  nx = max(2, round((L - H) / (H / (n / 2))));
  xs = H + (L - H) * linspace(0, 1, nx + 1);
  B = [A(n + 1, 1:m); (n + 1)^2 + reshape(1:nx * m, m, nx)'];   % B(k, i): downstream grid
  X = [reshape(Xa', [], 1), reshape(Ya', [], 1); kron(xs(2:end)', ones(m, 1)), repmat(yR', nx, 1)];
  T = [quads(A); quads(B)];
  d = X(T(:,2),:) - X(T(:,1),:); e = X(T(:,3),:) - X(T(:,1),:);
  neg = d(:,1) .* e(:,2) - d(:,2) .* e(:,1) < 0;      % make every triangle counterclockwise
  T(neg,:) = T(neg, [1 3 2]);
  nd.sym    = A(:, n + 1);                            % x = 0, a < y < H
  nd.arc    = A(1, :)';
  nd.axis   = [A(:, 1); B(2:end, 1)];
  nd.wall   = [A(n + 1, m:n + 1)'; B(2:end, m)];
  nd.outlet = B(nx + 1, :)';
end

function T = quads(M)
% Two triangles for each cell of the structured grid of node numbers M.
  p = M(1:end-1, 1:end-1); q = M(2:end, 1:end-1); s = M(2:end, 2:end); u = M(1:end-1, 2:end);
  T = [p(:), q(:), s(:); p(:), s(:), u(:)];
end

function u = solve_dirichlet(K, f, fixed, values)
% Minimize 1/2 u'Ku - f'u with u = values on the fixed nodes.
  n = size(K, 1);
  u = zeros(n, 1); u(fixed) = values;
  free = setdiff((1:n)', fixed);
  u(free) = K(free, free) \ (f(free) - K(free, fixed) * u(fixed));
end

function s = solve_flow(a, n, par)
  U = par.U; H = par.H;
  [X, T, th, nd] = make_mesh(a, n, par);
  [K, Gx, Gy, A] = vm_p1(X, T);
  nn = size(X, 1);
  % potential: load U int phi(L, y) dy (trapezoidal = exact for linear elements), phi = 0 on x = 0
  f = zeros(nn, 1); out = nd.outlet; hy = diff(X(out, 2));
  f(out(1:end-1)) = f(out(1:end-1)) + U * hy / 2;
  f(out(2:end))   = f(out(2:end))   + U * hy / 2;
  phi = solve_dirichlet(K, f, nd.sym, 0);
  % stream function: psi = 0 on axis and cylinder, U*H on the wall, U*y at the outlet; no load
  fixed = unique([nd.axis; nd.arc; nd.wall; nd.outlet]);
  vals = U * H * double(ismember(fixed, nd.wall));
  io = ismember(fixed, nd.outlet); vals(io) = U * X(fixed(io), 2);
  psi = solve_dirichlet(K, zeros(nn, 1), fixed, vals);
  s.E    = 0.5 * (phi' * (K * phi)) - f' * phi;
  s.Tpsi = 0.5 * (psi' * (K * psi));
  % speed on the cylinder: there d(phi)/dn = 0, so |v| is the derivative of phi along the arc
  s.vt = gradient2(phi(nd.arc)', a * (th(2) - th(1)));
  % speed at the nodes: area-weighted average of the (constant) element gradients; on the arc, |vt|
  gx = sum(Gx .* phi(T), 2); gy = sum(Gy .* phi(T), 2);
  w  = accumarray(T(:), repmat(A, 3, 1), [nn, 1]);
  vx = accumarray(T(:), repmat(A .* gx, 3, 1), [nn, 1]) ./ w;
  vy = accumarray(T(:), repmat(A .* gy, 3, 1), [nn, 1]) ./ w;
  s.speed = hypot(vx, vy); s.speed(nd.arc) = abs(s.vt');
  s.X = X; s.T = T; s.phi = phi; s.psi = psi; s.th = th; s.N = nn;
end

function d = gradient2(f, h)
% Derivative of the samples f (a row, uniform spacing h): centred differences inside, one-sided
% second-order differences at the two ends (numpy.gradient with edge_order = 2).
  d = zeros(size(f));
  d(2:end-1) = (f(3:end) - f(1:end-2)) / (2 * h);
  d(1)   = (-3 * f(1) + 4 * f(2) - f(3)) / (2 * h);
  d(end) = ( 3 * f(end) - 4 * f(end-1) + f(end-2)) / (2 * h);
end

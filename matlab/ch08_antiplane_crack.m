function nfail = ch08_antiplane_crack()
%CH08_ANTIPLANE_CRACK  Antiplane shear at the tip of a crack: perfect plasticity by alternate
% minimization.
%
% MATLAB/Octave version of the notebook ch08_antiplane_crack.ipynb, companion to "Variational
% Methods in Computational Mechanics" (S. Vidoli), Chapter 8, Section "Perfect Plasticity",
% Example "Antiplane Shear at the Tip of a Crack".
%
% In antiplane shear the displacement is u(x, y) e_z, the plastic strain is described by a
% vector gamma, and one step of the incremental problem of the book, starting from gamma = 0, is
%     min over u, gamma of  int ( mu/2 |grad u - gamma|^2 + tau_c |gamma| ) dx,
% with the shear stress tau = mu (grad u - gamma) and the yield criterion |tau| <= tau_c.
%
% The domain is the upper half of a disk of radius R_inf centred at the tip of a crack that
% runs along the negative x-axis. By symmetry u = 0 on the ligament ahead of the tip, while the
% crack lip is free. On the outer circle we impose the exact solution of Hult and McClintock
% (1957): the plastic zone is a disk of radius R that passes through the tip and lies ahead of
% it; outside it the field is the elastic crack-tip field of a crack whose tip is shifted by R;
% inside it u = (2 tau_c R/mu) sin(theta), with theta the polar angle at the tip.
%
% How to use it: change the parameters below and run again (>> ch08_antiplane_crack).

% ---------------------------------------------------------------- PARAMETERS
mu = 1.0; tau_c = 1.0;   % shear modulus and yield stress in shear
R      = 1.0;            % radius of the exact plastic zone (it fixes the load)
R_inf  = 10.0;           % radius of the computational half disk, centred at the tip
n_r = 60; n_t = 72;      % rings and angular sectors of the polar mesh
grade  = 2.0;            % rings at radii R_inf * (j/n_r)^grade: denser near the tip
max_it = 1000;           % iterations of the alternate minimization
% ---------------------------------------------------------------------------
nfail = 0;

%% 1. Mesh and exact solution
% A polar mesh centred at the tip P = (0, 0): rays at the angles theta_i = pi i/n_t, rings
% graded towards the tip. Inside the plastic zone the exact u depends on theta only, and the
% rays of the mesh follow it. The centre of the exact plastic disk is O = (R, 0).
th  = linspace(0, pi, n_t + 1);
rho = R_inf * ((1:n_r) / n_r).^grade;
[TH, RHO] = ndgrid(th, rho);                         % one column per ring
X = [0, 0; RHO(:) .* cos(TH(:)), RHO(:) .* sin(TH(:))];
nn = size(X, 1);
% idx(j+1, i+1): node on ring j and ray i (ring 0 = the tip, node 1)
idx = [ones(1, n_t + 1); 1 + reshape(1:n_r * (n_t + 1), n_t + 1, n_r)'];
a = idx(2:n_r, 1:n_t); b = idx(3:n_r+1, 1:n_t); c = idx(3:n_r+1, 2:n_t+1); d = idx(2:n_r, 2:n_t+1);
T = [ones(n_t, 1), idx(2, 1:n_t)', idx(2, 2:n_t+1)'; a(:), b(:), c(:); a(:), c(:), d(:)];
ne = size(T, 1);
fprintf('%d nodes, %d triangles\n', nn, ne);

%% 2. The solver: the code of the potential flow, plus a projection
% - Stiffness matrix: linear triangles, assembled exactly as for the potential flow of Section
%   8.1 (vm_p1.m); it does not change during the iterations, and it is factorized once
%   (Cholesky, with a fill-reducing permutation).
% - Essential conditions: u = 0 on the ligament (theta = 0), u = u_exact on the outer circle;
%   the crack lip (theta = pi) is free.
% - Alternate minimization: at fixed gamma (constant on each element) the displacement solves
%   K U = f_p, with the nodal forces int mu gamma . grad(phi_i); at fixed u the trial stress
%   mu grad(u_h) of each element is projected on the disk |tau| <= tau_c, and
%   gamma = grad(u_h) - tau/mu.
[K, Gx, Gy, A] = vm_p1(X, T, mu);

outer = idx(n_r + 1, :)';
fixed = unique([idx(:, 1); outer]);                  % ligament (with the tip) and outer circle
ubar = zeros(nn, 1); ubar(outer) = u_exact(X(outer, :), R, tau_c, mu);
free = setdiff((1:nn)', fixed);
Kff = K(free, free); Kfc = K(free, fixed);
[Rc, flag, perm] = chol((Kff + Kff') / 2, 'vector'); % Rc'*Rc = Kff(perm, perm)
if flag ~= 0, error('the stiffness matrix is not positive definite'); end

u = ubar; gam = zeros(ne, 2); E = zeros(max_it, 1); nf = numel(free);
for m = 1:max_it
  fe = mu * A .* (gam(:,1) .* Gx + gam(:,2) .* Gy);  % nodal forces of each element (ne x 3)
  f = accumarray(T(:), fe(:), [nn, 1]);
  rhs = f(free) - Kfc * ubar(fixed);
  z = zeros(nf, 1); z(perm) = Rc \ (Rc' \ rhs(perm));
  u(free) = z;
  g = [sum(Gx .* u(T), 2), sum(Gy .* u(T), 2)];      % gradient of u_h on each element
  tr = mu * g;                                       % trial stress ...
  tau = tr ./ max(1, sqrt(sum(tr.^2, 2)) / tau_c);   % ... projected on the disk |tau| <= tau_c
  gam = g - tau / mu;
  E(m) = sum(A .* (0.5 * mu * sum((g - gam).^2, 2) + tau_c * sqrt(sum(gam.^2, 2))));
end
fprintf('energy after %d iterations: %.6f\n', max_it, E(end));

%% 3. The plastic zone
% Colours: |tau_h|/tau_c on each element; the plastic elements, where the stress is on the
% yield circle, are the brightest. The dashed circle is the exact plastic zone of radius R,
% through the tip.
yielded = sqrt(sum(gam.^2, 2)) > 1e-10;
figure; hold on;
patch('Faces', T, 'Vertices', X, 'FaceVertexCData', sqrt(sum(tau.^2, 2)) / tau_c, 'FaceColor', 'flat', 'EdgeColor', 'none');
colormap(hot); caxis([0 1]); colorbar;
tt = linspace(0, pi, 200);
plot(R + R * cos(tt), R * sin(tt), 'c--', 'LineWidth', 1.2);
plot([-3 * R, 0], [0, 0], 'k', 'LineWidth', 3);      % the crack lip
axis equal; xlim([-3 * R, 3.5 * R]); ylim([0, 2.2 * R]); title('|tau_h|/tau_c');

area_h = sum(A(yielded)); area = pi * R^2 / 2;
Ty = T(yielded, :);
ahead = max(X(Ty(:), 1));
fprintf('plastic area %.4f, exact %.4f (%+.1f%%); plastic zone ahead of the tip up to x = %.3f R, exact 2 R\n', ...
        area_h, area, 100 * (area_h / area - 1), ahead / R);

%% 4. Displacement and convergence
% Left: the displacement on the circle rho = R/2 around the tip, against the exact one. Inside
% the plastic zone it is (2 tau_c R/mu) sin(theta), a field of the dislocation type: its
% gradient grows like 1/rho, so that u is not in H1, and yet the energy is finite.
% Right: the energy of the iterates against the exact minimum, computed by quadrature from the
% exact solution. The alternate minimization lowers the energy at every iteration, roughly like
% 1/m at first; after a few hundred iterations what is left is the error of the mesh.
rho_q = linspace(0, R_inf, 3001); rho_q = rho_q(2:end); ph_q = linspace(0, pi, 3001);
inner = zeros(size(rho_q));
for k = 1:numel(rho_q)                               % integral over the angle, one radius at a time
  r_O = hypot(rho_q(k) * cos(ph_q) - R, rho_q(k) * sin(ph_q));   % distance from the centre of the plastic disk
  dens = (r_O >= R) .* (tau_c^2 * R ./ (2 * mu * max(r_O, R)));  % elastic energy density
  inner(k) = trapz(ph_q, dens * rho_q(k));
end
E_exact = trapz(rho_q, inner) + 3 * pi * tau_c^2 * R^2 / (4 * mu);

[~, j] = min(abs(rho - R / 2));
ring = idx(j + 1, :)';
figure;
subplot(1, 2, 1); hold on;
plot(th * 180 / pi, u(ring) * mu / (tau_c * R), 'o', 'MarkerSize', 3);
plot(tt * 180 / pi, u_exact(rho(j) * [cos(tt'), sin(tt')], R, tau_c, mu) * mu / (tau_c * R), 'k-');
grid on; xlabel('theta (degrees)'); ylabel('u mu/(tau_c R)'); legend('finite elements', 'exact', 'Location', 'south');
subplot(1, 2, 2);
rel = (E - E_exact) / E_exact;
loglog(1:max_it, rel, '-'); grid on; xlabel('iteration m'); ylabel('(E_m - E_{exact})/E_{exact}');
fprintf('energy: computed %.5f, exact %.5f, relative error %.1e\n', E(end), E_exact, rel(end));
its = [10 100 300 1000]; its = its(its <= max_it);
for m = its
  fprintf('  after %4d iterations: relative error %.1e\n', m, rel(m));
end

%% Checks against the Python notebook
fprintf('checks:\n');
if isequal([mu, tau_c, R, R_inf, n_r, n_t, grade, max_it], [1, 1, 1, 10, 60, 72, 2, 1000])
  nfail = nfail + vm_check('nodes and triangles', [nn, ne], [4381, 8568], 0, 'abs');
  nfail = nfail + vm_check('energy after 1000 iterations (16.458743)', E(end), 16.458743, 1e-6);
  nfail = nfail + vm_check('exact energy (16.45403)', E_exact, 16.45403, 1e-6);
  nfail = nfail + vm_check('plastic area (1.5365)', area_h, 1.5365, 5e-3);
  nfail = nfail + vm_check('plastic zone ahead of the tip (2.023 R)', ahead / R, 2.023, 5e-3);
  nfail = nfail + vm_check('energy error after 10, 100, 300, 1000 iterations', rel(its), [5.2e-03 8.8e-04 4.7e-04 2.9e-04], 3e-2);
else
  fprintf('  parameters changed: no reference values\n');
end

% Things to try
% 1. Change R (the load): the plastic zone grows as a disk through the tip, always tangent to
%    the crack direction.
% 2. Coarsen the mesh (n_r = 20, n_t = 24): which features of the plastic zone survive?
% 3. Set grade = 1.0: the rings are no longer denser at the tip. How does the plastic area
%    react?
% 4. Count the iterations needed to reach an energy error of 1e-6 for R = 0.5, 1, 2: does the
%    alternate minimization slow down as the plastic zone grows?
% 5. Replace max(1, ...) in the projection by 1: no yield criterion, linear elasticity. What
%    happens to the stress at the tip?

if nargout == 0, clear nfail; end
end

% ------------------------------------------------------------------------------------------
function u = u_exact(X, R, tau_c, mu)
% The solution of Hult and McClintock at the points X (n x 2).
  x = X(:,1) - R; y = X(:,2);                        % coordinates from the centre O of the plastic disk
  r = hypot(x, y); theta = atan2(y, x);
  vth = atan2(X(:,2), X(:,1));                       % polar angle at the tip
  elastic = 2 * tau_c / mu * sqrt(R * r) .* sin(theta / 2);
  plastic = 2 * tau_c / mu * R * sin(vth);
  u = elastic; u(r < R) = plastic(r < R);
end

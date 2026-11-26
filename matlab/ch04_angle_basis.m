function nfail = ch04_angle_basis()
%CH04_ANGLE_BASIS  Angles between functions: how much does a new monomial add?
%
% MATLAB/Octave version of the notebook ch04_angle_basis.ipynb, companion to
% "Variational Methods in Computational Mechanics" (S. Vidoli), Chapter 4, Section "Inner
% Product Spaces" (the angle between two functions, Example "Monomials Are Nearly Parallel").
%
% An inner product turns a space of functions into a geometric space: the Cauchy-Schwarz
% inequality lets us define the angle theta between two non-zero functions,
%     cos(theta) = <u, v> / (|u| |v|).
% When we approximate the solution of a variational problem by a combination of a few chosen
% functions, each new function should bring a new direction. This script measures how new
% those directions really are, for the most natural choice, the monomials 1, x, x^2, ...
%
% How to use it: change the parameters below and run again (>> ch04_angle_basis).

% ---------------------------------------------------------------- PARAMETERS
N       = 8;            % number of basis functions
family  = 'monomials';  % 'monomials': 1, x, ..., x^(N-1)
                        % 'bubbles':   x(1-x), x^2(1-x), ...  (vanish at both ends, as in a clamped bar)
                        % 'sines':     sin(pi x), sin(2 pi x), ...
product = 'L2';         % 'L2':     <u,v> = int u v dx
                        % 'H1':     <u,v> = int (u v + u' v') dx
                        % 'energy': <u,v> = int u' v' dx  (an inner product only for functions vanishing at an end)
% ---------------------------------------------------------------------------
nfail = 0;

%% 1. The basis functions and the inner product
% All integrals on (0,1) are computed with Gauss-Legendre quadrature on 200 points: exact for
% polynomials up to degree 399, and accurate to machine precision for the sines. Each family
% returns the values of the functions and of their derivatives at the quadrature points
% (one row per function).
[xg, wg] = vm_gauss(200);
xq = (xg + 1) / 2; wq = wg / 2;                    % quadrature on (0,1)

[phi, dphi] = basis(family, N, xq);
G = gram_matrix(phi, dphi, product, wq);

x = linspace(0, 1, 400);
f = basis(family, N, x);
figure; plot(x, f ./ sqrt(diag(G)));
title(sprintf('%s, normalized in the %s norm', family, product)); xlabel('x');

% For monomials and the L2 product the Gram matrix has a closed form,
% <x^i, x^j> = int_0^1 x^(i+j) dx = 1/(i+j+1): it is the Hilbert matrix.
m = min(N, 5);
fprintf([repmat('%8.4f', 1, m) '\n'], G(1:m, 1:m)');

%% 2. Angles between pairs of functions
% The matrix cos(theta_ij) = G_ij / sqrt(G_ii G_jj). Values close to 1 mean nearly parallel
% functions.
d = sqrt(diag(G));
C = G ./ (d * d');
figure; imagesc(C); caxis([-1 1]); axis image; colorbar; title('cos(theta_{ij})');
last_two = acosd(C(N, N-1));
fprintf('angle between the last two functions: %.3f degrees\n', last_two);

%% 3. How much is new? The angle with the span of the previous functions
% Pairwise angles do not tell the whole story: a new function can be far from each of its
% predecessors and still be almost a combination of them. The relevant angle theta_n is the one
% between phi_n and the subspace spanned by phi_0, ..., phi_(n-1):
%     sin(theta_n) = (distance of phi_n from that subspace) / |phi_n|.
% The distance is exactly what the Gram-Schmidt procedure computes at step n, before
% normalizing. In matrix form, Gram-Schmidt is the Cholesky factorization G = L L', and the
% distance is the diagonal entry L_nn.
%
% For the monomials in L2(0,1) there is a closed form, sin(theta_n) = 1/binomial(2n, n) (the
% part of x^n orthogonal to the lower powers is the Legendre polynomial of degree n, divided by
% its leading coefficient).
closed_form = strcmp(family, 'monomials') && strcmp(product, 'L2');
[Lc, flag] = chol(G, 'lower');
theta = []; theta_exact = [];
if flag > 0
  fprintf('Cholesky failed: in double precision the last functions are indistinguishable from\n');
  fprintf('combinations of the previous ones. Reduce N.\n');
else
  theta = asind(min(diag(Lc) ./ sqrt(diag(G)), 1));
  if closed_form, fprintf(' n   theta_n [deg]   exact (monomials, L2)\n'); else, fprintf(' n   theta_n [deg]\n'); end
  for n = 0:N-1
    fprintf('%2d   %12.6f', n, theta(n + 1));
    if closed_form && n > 0
      theta_exact(n) = asind(1 / nchoosek(2*n, n)); %#ok<AGROW>
      fprintf('   %12.6f', theta_exact(n));
    end
    fprintf('\n');
  end
end
% Each new monomial adds less than the previous one: roughly, theta_n is divided by 4 at every
% step. The first entry, 90 degrees, is a convention: phi_0 has no predecessors.

%% Checks against the Python notebook
fprintf('checks:\n');
if closed_form && N <= 9 && flag == 0
  nfail = nfail + vm_check('theta_n against 1/binomial(2n, n)', theta(2:end), theta_exact, 1e-4);
  if N == 8
    nfail = nfail + vm_check('angle between x^6 and x^7 (4.096 degrees)', last_two, 4.096, 2e-4);
    nfail = nfail + vm_check('theta_7 (0.016695 degrees)', theta(8), 0.016695, 1e-4);
  end
else
  fprintf('  parameters changed: no reference values\n');
end

% Things to try
% 1. Increase N: from which N does the Cholesky factorization fail? The new monomials are then,
%    in double precision, combinations of the previous ones.
% 2. Set family = 'sines': the functions sin(n pi x) are orthogonal in L2, and every theta_n is
%    90 degrees. Are they still orthogonal for product = 'H1'? And for product = 'energy'?
% 3. Set family = 'bubbles' and product = 'energy': the polynomials x^(n+1) (1-x) vanish at both
%    ends, as the displacement of a bar clamped at both ends. Do they bring more novelty than
%    the monomials?

if nargout == 0, clear nfail; end
end

% ------------------------------------------------------------------------------------------
function [phi, dphi] = basis(family, N, x)
% Values and derivatives of the N basis functions at the points x (arrays N x numel(x)).
  n = (0:N-1)';
  switch family
    case 'monomials'
      phi  = x.^n;
      dphi = n .* x.^max(n - 1, 0);
    case 'bubbles'                                  % x^(n+1) (1-x)
      phi  = x.^(n + 1) .* (1 - x);
      dphi = (n + 1) .* x.^n .* (1 - x) - x.^(n + 1);
    case 'sines'
      phi  = sin((n + 1) * pi * x);
      dphi = (n + 1) * pi .* cos((n + 1) * pi * x);
    otherwise
      error('unknown family: %s', family);
  end
end

function G = gram_matrix(phi, dphi, product, wq)
% G_ij = <phi_i, phi_j> computed by quadrature.
  switch product
    case 'L2'
      G = (phi .* wq) * phi';
    case 'H1'
      G = (phi .* wq) * phi' + (dphi .* wq) * dphi';
    case 'energy'
      G = (dphi .* wq) * dphi';
    otherwise
      error('unknown product: %s', product);
  end
  G = (G + G') / 2;
end

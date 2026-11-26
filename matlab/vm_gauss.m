function [x, w] = vm_gauss(n)
%VM_GAUSS  Gauss-Legendre points and weights on (-1, 1), as row vectors.
%   Golub-Welsch: the points are the eigenvalues of the Jacobi matrix of the
%   Legendre polynomials, the weights come from the first components of the
%   eigenvectors. (Python: numpy.polynomial.legendre.leggauss.)
  if n == 1
    x = 0; w = 2; return
  end
  k = 1:n-1;
  b = k ./ sqrt(4*k.^2 - 1);
  [V, D] = eig(diag(b, 1) + diag(b, -1));
  [x, i] = sort(diag(D));
  w = 2 * (V(1, i)').^2;
  x = (x - flipud(x)) / 2;          % enforce the symmetry lost to round-off
  w = (w + flipud(w)) / 2;
  x = x'; w = w';
end

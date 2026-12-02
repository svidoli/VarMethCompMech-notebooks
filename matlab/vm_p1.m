function [K, Gx, Gy, A] = vm_p1(X, T, k)
%VM_P1  Linear triangles: stiffness matrix, gradients of the hat functions, areas.
%   X: nodes (n x 2), T: triangles (ne x 3), k: coefficient, a scalar or one value per triangle.
%   K(i,j) = int k grad(phi_i).grad(phi_j);  Gx, Gy (ne x 3): the constant x- and y-derivatives
%   of the three hat functions of each triangle;  A (ne x 1): the areas.
%
%   With J_e = [x2 - x1, x3 - x1] the Jacobian matrix of the affine map of the triangle, the
%   gradients are the columns of J_e^{-T} [-1 1 0; -1 0 1]; the 2 x 2 inverse is written out,
%   so that all the triangles are treated at once.
  if nargin < 3, k = 1; end
  d2 = X(T(:,2),:) - X(T(:,1),:);
  d3 = X(T(:,3),:) - X(T(:,1),:);
  dJ = d2(:,1).*d3(:,2) - d2(:,2).*d3(:,1);            % det J_e = +- 2|T_e|
  Gx = [d2(:,2) - d3(:,2),  d3(:,2), -d2(:,2)] ./ dJ;
  Gy = [d3(:,1) - d2(:,1), -d3(:,1),  d2(:,1)] ./ dJ;
  A  = abs(dJ) / 2;
  n  = size(X, 1);
  K  = sparse(n, n);
  for a = 1:3
    for b = 1:3
      K = K + sparse(T(:,a), T(:,b), k .* A .* (Gx(:,a).*Gx(:,b) + Gy(:,a).*Gy(:,b)), n, n);
    end
  end
end

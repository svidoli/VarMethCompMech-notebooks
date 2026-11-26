function [xs, ys] = vm_tricontour(X, T, v, levels)
%VM_TRICONTOUR  Level lines of a piecewise linear function on a triangular mesh.
%   [xs, ys] = vm_tricontour(X, T, v, levels) returns the segments, separated by NaN, ready
%   for plot(xs, ys). On each triangle a level line is a straight segment between the two
%   sides where v - level changes sign. (Python: matplotlib tricontour.)
  v = v(:); xs = []; ys = [];
  side = [1 2; 2 3; 3 1];
  for c = levels(:)'
    s = reshape(v(T) > c, size(T));
    cut = find(any(s, 2) & ~all(s, 2));               % triangles crossed by the level
    if isempty(cut), continue, end
    m = numel(cut);
    P1 = nan(m, 2); P2 = nan(m, 2); cnt = zeros(m, 1);
    for k = 1:3
      i = T(cut, side(k,1)); j = T(cut, side(k,2));
      cr = s(cut, side(k,1)) ~= s(cut, side(k,2));    % is this side crossed?
      w = (c - v(i)) ./ (v(j) - v(i));
      p = X(i,:) + w .* (X(j,:) - X(i,:));
      first = cr & cnt == 0; second = cr & cnt == 1;
      P1(first,:) = p(first,:); P2(second,:) = p(second,:);
      cnt = cnt + cr;
    end
    sx = [P1(:,1), P2(:,1), nan(m,1)]'; sy = [P1(:,2), P2(:,2), nan(m,1)]';
    xs = [xs; sx(:)]; ys = [ys; sy(:)];               %#ok<AGROW>
  end
end

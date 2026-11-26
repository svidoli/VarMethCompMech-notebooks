function nfail = vm_check(label, value, reference, tol, mode)
%VM_CHECK  Compare a computed value with the one of the Python notebook.
%   nfail = vm_check(label, value, reference, tol)        relative deviation, entry by entry
%   nfail = vm_check(label, value, reference, tol, 'abs') absolute deviation
%   Prints PASS or FAIL and returns 0 or 1.
  if nargin < 5, mode = 'rel'; end
  value = double(value(:)); reference = double(reference(:));
  if numel(value) ~= numel(reference)
    dev = Inf;
  elseif strcmp(mode, 'abs')
    dev = max(abs(value - reference));
  else
    den = abs(reference); den(den == 0) = 1;
    dev = max(abs(value - reference) ./ den);
  end
  ok = dev <= tol;                  % false if dev is NaN
  tags = {'FAIL', 'PASS'};
  fprintf('  [%s] %-58s deviation %.1e (tolerance %.0e)\n', tags{ok + 1}, label, dev, tol);
  nfail = double(~ok);
end

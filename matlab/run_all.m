% RUN_ALL  Run every script of the folder and compare the results with the Python notebooks.
%
%   MATLAB:  >> run_all
%   Octave:  $ octave run_all.m 2>&1 | tee run_all.log
%
% Each script prints its results and a list of checks, PASS or FAIL, against the numbers
% printed by the corresponding Jupyter notebook. Figures are drawn but not shown here;
% run a single script (for instance >> ch04_angle_basis) to see them.

close all
if exist('OCTAVE_VERSION', 'builtin'), more off; end
set(0, 'DefaultFigureVisible', 'off');

names = {'appA_condition_number', 'ch04_angle_basis', 'ch04_riesz_bar', ...
         'ch06_cantilever_modes', 'ch06_soft_segment', 'ch07_mixed_euler_beam', ...
         'ch07_timoshenko_locking', 'ch08_cylinder_channel', 'ch08_antiplane_crack', ...
         'ch08_thermal_bridge', 'ch08_damage_bar'};
summary = cell(numel(names), 1);
for k = 1:numel(names)
  fprintf('\n================ %s ================\n', names{k});
  t0 = tic;
  try
    nf = feval(names{k});
    if nf == 0, summary{k} = 'ok'; else, summary{k} = sprintf('%d check(s) FAILED', nf); end
  catch err
    fprintf('  [ERROR] %s\n', err.message);
    for s = 1:min(3, numel(err.stack))
      fprintf('          in %s, line %d\n', err.stack(s).name, err.stack(s).line);
    end
    summary{k} = 'ERROR';
  end
  summary{k} = sprintf('%-18s (%.1f s)', summary{k}, toc(t0));
  close all
end
set(0, 'DefaultFigureVisible', 'on');

fprintf('\n================ summary ================\n');
if exist('OCTAVE_VERSION', 'builtin'), fprintf('Octave %s\n', version); else, fprintf('MATLAB %s\n', version); end
for k = 1:numel(names)
  fprintf('%-26s %s\n', names{k}, summary{k});
end

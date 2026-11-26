# MATLAB / Octave versions of the notebooks

One `.m` file for each Jupyter notebook of the parent folder, with the same name, the same parameters, the same
sections and the same numbers. They need MATLAB R2016b or later, with no toolbox, or a recent GNU Octave.

## How to run them

Put this folder on the path, or make it the current folder, and call a script by its name:

```
>> ch04_angle_basis
```

Each file opens with a block of parameters: change them, save and run again. The parts of a notebook that were
Python functions are local functions at the end of the file.

Each script ends with a list of checks, `PASS` or `FAIL`, that compare its results with the numbers printed by
the Python notebook (for the default parameters). To run all of them:

```
>> run_all                                   % MATLAB
$ octave run_all.m 2>&1 | tee run_all.log    # Octave, from a terminal
```

## Files

| File | Notebook |
|---|---|
| `appA_condition_number.m` | Condition number of a linear system |
| `ch04_angle_basis.m` | Angles between functions |
| `ch04_riesz_bar.m` | Solving a bar with the Riesz theorem |
| `ch06_cantilever_modes.m` | The modes of a cantilever as a Galerkin basis |
| `ch06_soft_segment.m` | A cantilever with a soft segment |
| `ch07_mixed_euler_beam.m` | The Euler cantilever, displacement and mixed |
| `ch07_timoshenko_locking.m` | Shear locking in a Timoshenko cantilever |
| `ch08_cylinder_channel.m` | Potential flow past a cylinder in a channel |
| `ch08_antiplane_crack.m` | Antiplane shear at the tip of a crack |
| `ch08_thermal_bridge.m` | Heat flow through a wall with a thermal bridge |
| `ch08_damage_bar.m` | Breaking a bar with gradient damage |
| `vm_gauss.m` | Gauss-Legendre points and weights (`numpy.polynomial.legendre.leggauss`) |
| `vm_p1.m` | Linear triangles: stiffness matrix, gradients of the hats, areas |
| `vm_tricontour.m` | Level lines on a triangular mesh (`matplotlib` `tricontour`) |
| `vm_check.m`, `run_all.m` | Comparison with the Python results |

## Differences from the Python notebooks

- `appA_condition_number`: the random numbers are not those of NumPy; the histograms differ in the details, the
  condition numbers do not.
- `ch08_damage_bar`: the bound-constrained minimization of the damage, L-BFGS-B in SciPy, is done by a projected
  Newton method written in the file (`box_qp`), so that no toolbox is needed.
- Plots: the speed of `ch08_cylinder_channel` is drawn with continuous colours instead of bands, and the
  isotherms of `ch08_thermal_bridge` carry no labels.

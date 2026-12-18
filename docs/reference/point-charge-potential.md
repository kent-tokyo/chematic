# Point-charge electrostatic potential

`chematic_surface::electrostatic::point_charge_potential_grid` evaluates the classical Coulomb potential of caller-supplied point charges on a regular grid. Site charges are in elementary charges, positions and grid vectors are in ångströms, and scalar values are in volts. `epsilon_r` is a uniform relative permittivity. The result is a `VolumetricGrid`, which can be passed to existing sampling, isosurface and OpenDX/Cube writers.

This is a classical point-charge approximation. It does not calculate an electronic density or a quantum electrostatic potential, and does not model periodic images or a spatially varying dielectric. The caller is responsible for selecting and validating partial charges. Grid points exactly coincident with a charge site are refused, and point and site-interaction limits bound resource use.

The output grid has no atom records because a Cube atom's charge field represents effective nuclear charge, not a partial charge. Grid formats do not consistently declare the scalar-field unit, so label exported values as volts outside the file. The coordinate unit remains explicit in the grid.

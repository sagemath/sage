py.install_sources(
  '__init__.py',
  'abc.pyx',
  'all.py',
  'cone.py',
  'cone_catalog.py',
  'cone_critical_angles.py',
  'cone_test.py',
  'convex_set.py',
  'fan.py',
  'fan_isomorphism.py',
  'fan_morphism.py',
  'hasse_diagram.py',
  'integral_points.pxi',
  'integral_points.py',
  'integral_points_generic_dense.pyx',
  'integral_points_integer_dense.pyx',
  'lattice_polytope.py',
  'linear_expression.py',
  'newton_polygon.py',
  'palp_normal_form.pyx',
  'point_collection.pyx',
  'polyhedral_complex.py',
  'pseudolines.py',
  'relative_interior.py',
  'ribbon_graph.py',
  'toric_lattice.py',
  'toric_lattice_element.pyx',
  'toric_plotter.py',
  'voronoi_diagram.py',
  subdir: 'sage/geometry',
)

extension_data = {
  'abc': files('abc.pyx'),
  'integral_points_generic_dense': files('integral_points_generic_dense.pyx'),
  'integral_points_integer_dense': files('integral_points_integer_dense.pyx'),
  'palp_normal_form': files('palp_normal_form.pyx'),
  'point_collection': files('point_collection.pyx'),
  'toric_lattice_element': files('toric_lattice_element.pyx'),
}

foreach name, pyx : extension_data
  deps = [py_dep, cysignals, flint, gmp]
  if name == 'palp_normal_form'
    deps += [gap]
  endif

  py.extension_module(
    name,
    sources: pyx,
    subdir: 'sage/geometry',
    install: true,
    include_directories: [inc_cpython, inc_ext, inc_flint, inc_rings],
    dependencies: deps,
  )

  all_deps_found = true
  foreach dep : deps
    if not dep.found()
      all_deps_found = false
      break
    endif
  endforeach
  if not all_deps_found
    configure_file(
      input: not_available,
      output: name + '.py',
      install_tag: 'python-runtime',
      install_dir: sage_install_dir / 'geometry',
      install: true,
      copy: true,
    )
  endif
endforeach

install_subdir('hyperbolic_space', install_dir: sage_install_dir / 'geometry')
install_subdir(
  'hyperplane_arrangement',
  install_dir: sage_install_dir / 'geometry',
)
subdir('polyhedron')
install_subdir(
  'riemannian_manifolds',
  install_dir: sage_install_dir / 'geometry',
)
subdir('triangulation')

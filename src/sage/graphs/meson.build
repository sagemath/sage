bliss = cc.find_library('bliss', required: get_option('bliss'), disabler: true)

mcqd = disabler()
mcqd = dependency('Mcqd', method: 'cmake', required: false, disabler: true)
if not mcqd.found()
  if cc.has_header('mcqd.h', required: get_option('mcqd'))
    # mcqd is a header-only library
    mcqd = declare_dependency()
  endif
endif

cliquer = dependency('libcliquer', required: false, disabler: true)
if not cliquer.found()
  # fallback for older versions without pkg-config
  cliquer = cc.find_library('cliquer', required: false, disabler: true)
endif

planarity = dependency('libplanarity', required: false, disabler: true)
if not planarity.found()
  # fallback for older versions without pkg-config
  planarity = cc.find_library(
    'planarity',
    required: false,
    disabler: true,
  )
endif
planarity_compile_args = []
if planarity.found()
  if cc.has_header('planarity/graphLib.h', dependencies: planarity)
    planarity_compile_args += '-DSAGE_PLANARITY_HAVE_GRAPHLIB_H'
  elif cc.has_header('planarity/graph.h', dependencies: planarity)
    planarity_compile_args += '-DSAGE_PLANARITY_HAVE_GRAPH_H'
  else
    error(
      'planarity library found, but neither planarity/graphLib.h nor planarity/graph.h is available',
    )
  endif
endif

py.install_sources(
  '__init__.py',
  'all.py',
  'asteroidal_triples.pyx',
  'bipartite_graph.py',
  'bliss.pyx',
  'centrality.pyx',
  'chrompoly.pyx',
  'cliquer.pxd',
  'cliquer.pyx',
  'cographs.py',
  'comparability.pyx',
  'connectivity.pxd',
  'connectivity.pyx',
  'convexity_properties.pxd',
  'convexity_properties.pyx',
  'cycle_enumeration.py',
  'digraph.py',
  'digraph_generators.py',
  'distances_all_pairs.pxd',
  'distances_all_pairs.pyx',
  'domination.py',
  'dot2tex_utils.py',
  'edge_connectivity.pyx',
  'generic_graph.py',
  'generic_graph_pyx.pxd',
  'generic_graph_pyx.pyx',
  'genus.pyx',
  'graph.py',
  'graph_coloring.pyx',
  'graph_database.py',
  'graph_editor.py',
  'graph_generators.py',
  'graph_generators_pyx.pyx',
  'graph_input.py',
  'graph_latex.py',
  'graph_list.py',
  'graph_plot.py',
  'graph_plot_js.py',
  'hyperbolicity.pyx',
  'hypergraph_generators.py',
  'independent_sets.pxd',
  'independent_sets.pyx',
  'isgci.py',
  'isoperimetric_inequalities.pyx',
  'line_graph.pyx',
  'lovasz_theta.py',
  'matching.py',
  'matching_covered_graph.py',
  'matchpoly.pyx',
  'mcqd.pxd',
  'mcqd.pyx',
  'morphisms.py',
  'orientations.py',
  'partial_cube.py',
  'path_enumeration.pyx',
  'planarity.pyx',
  'polytopes.py',
  'pq_trees.py',
  'print_graphs.py',
  'schnyder.py',
  'spanning_tree.pyx',
  'strongly_regular_db.pyx',
  'traversals.pxd',
  'traversals.pyx',
  'tutte_polynomial.py',
  'views.pyx',
  'weakly_chordal.pyx',
  subdir: 'sage/graphs',
)


extension_data = {
  'asteroidal_triples': files('asteroidal_triples.pyx'),
  'centrality': files('centrality.pyx'),
  'chrompoly': files('chrompoly.pyx'),
  'cliquer': files('cliquer.pyx'),
  'comparability': files('comparability.pyx'),
  'connectivity': files('connectivity.pyx'),
  'convexity_properties': files('convexity_properties.pyx'),
  'distances_all_pairs': files('distances_all_pairs.pyx'),
  'generic_graph_pyx': files('generic_graph_pyx.pyx'),
  'genus': files('genus.pyx'),
  'graph_generators_pyx': files('graph_generators_pyx.pyx'),
  'hyperbolicity': files('hyperbolicity.pyx'),
  'independent_sets': files('independent_sets.pyx'),
  'isoperimetric_inequalities': files('isoperimetric_inequalities.pyx'),
  'line_graph': files('line_graph.pyx'),
  'matchpoly': files('matchpoly.pyx'),
  'planarity': files('planarity.pyx'),
  'spanning_tree': files('spanning_tree.pyx'),
  'strongly_regular_db': files('strongly_regular_db.pyx'),
  'views': files('views.pyx'),
  'weakly_chordal': files('weakly_chordal.pyx'),
}

foreach name, pyx : extension_data
  deps = [py_dep, cysignals, flint, gmp]
  c_args = []
  if name == 'cliquer'
    deps += cliquer
  elif name == 'planarity'
    deps += planarity
    c_args += planarity_compile_args
  endif
  py.extension_module(
    name,
    sources: pyx,
    subdir: 'sage/graphs',
    install: true,
    c_args: c_args,
    include_directories: [
      inc_cpython,
      inc_data_structures,
      inc_flint,
      inc_rings,
    ],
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
      install_dir: sage_install_dir / 'graphs',
      install: true,
      copy: true,
    )
  endif
endforeach

extension_data_cpp = {
  'edge_connectivity': files('edge_connectivity.pyx'),
  'graph_coloring': files('graph_coloring.pyx'),
  'path_enumeration': files('path_enumeration.pyx'),
  'traversals': files('traversals.pyx'),
}

foreach name, pyx : extension_data_cpp
  deps = [py_dep, cysignals, flint, gmp, planarity]
  py.extension_module(
    name,
    sources: pyx,
    subdir: 'sage/graphs',
    install: true,
    override_options: ['cython_language=cpp'],
    include_directories: [
      inc_cpython,
      inc_data_structures,
      inc_flint,
      inc_rings,
    ],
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
      install_dir: sage_install_dir / 'graphs',
      install: true,
      copy: true,
    )
  endif
endforeach

deps = [py_dep, cysignals, bliss]
py.extension_module(
  'bliss',
  sources: files('bliss.pyx'),
  subdir: 'sage/graphs',
  install: true,
  override_options: ['cython_language=cpp'],
  include_directories: [inc_cpython, inc_data_structures, inc_flint, inc_rings],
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
    output: 'bliss.py',
    install_tag: 'python-runtime',
    install_dir: sage_install_dir / 'graphs',
    install: true,
    copy: true,
  )
endif

deps = [py_dep, cysignals, mcqd]
py.extension_module(
  'mcqd',
  sources: files('mcqd.pyx'),
  subdir: 'sage/graphs',
  install: true,
  override_options: ['cython_language=cpp'],
  include_directories: [inc_cpython, inc_data_structures, inc_flint, inc_rings],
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
    output: 'mcqd.py',
    install_tag: 'python-runtime',
    install_dir: sage_install_dir / 'graphs',
    install: true,
    copy: true,
  )
endif

# Record in the config file whether or not optional packages were
# found, so that we don't have to look for them at runtime.
conf_data.set10('BLISS_ENABLED', bliss.found())
conf_data.set10('MCQD_ENABLED', mcqd.found())

subdir('base')
subdir('generators')
subdir('graph_decompositions')
subdir('tests')

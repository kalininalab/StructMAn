project('smssp', 'cpp',
  default_options : ['cpp_std=c++14'],
  version: '3.0.7',
)

version_string = meson.project_version()
add_project_arguments('-DPACKAGE_VERSION="@0@"'.format(version_string), language: 'cpp')

boost_dep = dependency('boost', modules : [
  'thread',
  'date_time',
  'iostreams',
  'program_options',
  'regex',
  'system',
])

smssp_sources = files(
  'src/dssp.cpp',
  'src/iocif.cpp',
  'src/mas.cpp',
  'src/mkdssp.cpp',
  'src/primitives-3d.cpp',
  'src/structure.cpp',
  'src/utils.cpp',
)

executable('smssp', smssp_sources,
  dependencies: boost_dep,
  install: true,
  # Needed for using boost from conda
  install_rpath: '$ORIGIN/../lib',
)

project(
  'gammaupc',
  ['c', 'fortran'],
  version: '1.0.0',
  default_options: ['buildtype=release']
)

py = import('python').find_installation(pure: false)

src_root = meson.project_source_root()
vendor_dir = src_root / 'fortran' / 'vendor' / 'gammaUPC-1.8'
api_dir = src_root / 'fortran' / 'api'
f2py_pyf = src_root / 'src' / 'gammaupc' / 'gammaupc.pyf'

fortran_sources = [
  vendor_dir / 'tbessk.f90',
  vendor_dir / 'tbessj.f90',
  vendor_dir / 'nielsen_generalized_polylog.f90',
  vendor_dir / 'interpolation.f90',
  vendor_dir / 'nintlib.f90',
  vendor_dir / 'OpticalGlauber_Geometry.f90',
  vendor_dir / 'ElasticPhotonPhotonFlux.f90',
  vendor_dir / 'fmin_module.f90',
  vendor_dir / 'elliptic_integral.f90',
  vendor_dir / 'photoabsorption.f90',
  api_dir / 'gamupc_api.f90',
]

incflag = '-I' + vendor_dir 

f2py_cmd = [
  py, '-m', 'numpy.f2py',
  '-c',
  '--backend', 'meson',
  '--f90flags=' + incflag,
  '--f77flags=' + incflag,
  f2py_pyf,
  '-m', '_gammaupc',
]

foreach s : fortran_sources
  f2py_cmd += [s]
endforeach

ext_suffix = run_command(
  py,
  ['-c', 'import sysconfig; print(sysconfig.get_config_var("EXT_SUFFIX"))'],
  check: true
).stdout().strip()

build_ext = custom_target(
  '_gammaupc_ext',
  output: '_gammaupc' + ext_suffix,
  command: f2py_cmd,
  build_by_default: true,
  console: true,
  install: true,
  install_dir: py.get_install_dir() / 'gammaupc',
)

py.install_sources(
  [
    'src/gammaupc/__init__.py',
    'src/gammaupc/core.py',
    'src/gammaupc/worker.py',
  ],
  subdir: 'gammaupc'
)
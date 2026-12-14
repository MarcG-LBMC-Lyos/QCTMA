from setuptools import setup, find_packages

setup(name='qctma',
      version='1.0.28',
      description="Injects material properties into Ansys CDB and LS-DYNA keyword meshes using DICOM data.",
      long_description="Injects material properties into Ansys CDB and LS-DYNA keyword meshes using DICOM data.",
      url='https://github.com/MarcG-LBMC-Lyos/QCTMA',
      author='Marc Gardegaront',
      author_email='m.gardegaront@gmail.com',
      license='GNU GPLv3',
      packages=find_packages(),
      package_data={'': ['*.json']},
      py_modules=['qctma', 'rw_cdb', 'mesh_io'],
      install_requires=['matplotlib>=2.2.5', 'numpy>=1.19.5', 'pydicom>=2.1.2', 'scipy>=1.5.4',
                        'reportlab>=3.5.66', 'nibabel>=5.2.0'
                        ],
      python_requires=">=3.6")
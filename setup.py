from setuptools import setup
from camspec_npipe_lite import __author__, __version__


setup(name="Camspec NPIPE Lite",
      version=__version__,
      description="Cobaya likelihood for the Camspec-NPIPE foreground-marginalized data",
      author=__author__,
      url="https://github.com/HTJense/camspec_npipe-lite",
      install_requires=["sacc>=0.12.0", "cobaya>=3.3"],
      extras_require={},
      packages=["camspec_npipe_lite"],
      package_data={"camspec_npipe_lite": ["data/*"]},
      classifiers=[
          "Programming Language :: Python :: 3"
      ])

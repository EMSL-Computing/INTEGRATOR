# from distutils.core import setup, find_packages
from setuptools import setup, find_packages

setup(
    # Application name:
    name="itops",

    # Version number (initial):
    version="0.1.0",

    # Application author details:
    author="Gihan Panapitiya",
    author_email="gihan.panapitiya@pnnl.gov",

    # Packages
    #packages=["mpet","mpet.utils", "mpet.models", "mpet.doa"],
    packages=find_packages(), 

    # Include additional files into the package
    include_package_data=True,

    # Details
    url="",

    #
    # license="LICENSE.txt",
    description="itops",

    # long_description=open("README.txt").read(),

    # Dependent packages (distributions)
    # install_requires=["openbabel"],
)


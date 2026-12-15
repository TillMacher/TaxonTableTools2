import setuptools

with open("README.md", "r") as fh:
    long_description = fh.read()

setuptools.setup(
    name="taxontabletools2",
    version="3.0.2",
    author="Till-Hendrik Macher",
    author_email="macher@uni-trier.de",
    description="Taxontabletools2 - A comprehensive, platform-independent graphical user interface software to explore and visualise DNA metabarcoding data",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://pypi.org/project/taxontabletools2",
    packages=setuptools.find_packages(),
    license="MIT",
    install_requires=[
        # Minimum versions: the oldest versions that were tested with TTT (Python 3.12 and 3.13).
        # Kept as low as possible so that pip does not replace packages that conda already installed.
        # GUI
        "streamlit>=1.50,<2",
        "stqdm>=0.0.5",
        "streamlit-sortables>=0.3.1",
        "watchdog>=4.0",
        # Data handling
        "pandas>=2.2.3",
        "numpy>=2.0,<3",
        "tables>=3.10.1",
        "openpyxl>=3.1.2",
        "xlsxwriter>=3.1.9",
        "biom-format>=2.1.17",
        "natsort>=8.4",
        "biopython>=1.84",
        "networkx>=3.2",
        "pyvis>=0.3.2",
        # Statistics / ecology
        "scipy>=1.13.1,<2",
        "scikit-learn>=1.5,<2",
        "scikit-bio>=0.6.2,<0.8",
        "statsmodels>=0.14.4",
        "pymannkendall>=1.4.3",
        # Plotting
        "plotly>=6.1.1,<7",
        "kaleido>=1.0,<2",
        "matplotlib>=3.8.4,<4",
        "matplotlib-venn>=1.1.1",
        "pycirclize>=1.7",
        # Geodata / GBIF
        "geopandas>=1.0.1,<2",
        "shapely>=2.0.4,<3",
        "pygbif>=0.6.4",
        # Utilities
        "requests>=2.31",
        "psutil>=6.0",
        "tqdm>=4.66.5",
        "update_checker>=0.18",
        "GitPython>=3.1.43",
    ],
    include_package_data=True,
    classifiers=[
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Programming Language :: Python :: 3.13",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
    ],
    python_requires=">=3.11",
    entry_points={
        "console_scripts": [
            "taxontabletools2 = taxontabletools2.__main__:main",
        ]
    },
)
import setuptools

with open("README.md", "r") as fh:
    long_description = fh.read()

setuptools.setup(
    name="taxontabletools2",
    version="3.0.1",
    author="Till-Hendrik Macher",
    author_email="macher@uni-trier.de",
    description="Taxontabletools2 - A comprehensive, platform-independent graphical user interface software to explore and visualise DNA metabarcoding data",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://pypi.org/project/taxontabletools2",
    packages=setuptools.find_packages(),
    license="MIT",
    install_requires=[
        # GUI
        "streamlit>=1.64.0,<2",
        "stqdm>=0.2.1",
        "streamlit-sortables>=0.3.1",
        "watchdog>=6.0.0",
        # Data handling
        "pandas>=2.3.3,<3",
        "numpy>=2.4.2,<3",
        "tables>=3.11.1",
        "openpyxl>=3.1.5",
        "xlsxwriter>=3.2.9",
        "biom-format>=2.1.17",
        "natsort>=8.4.0",
        "biopython>=1.85",
        "networkx>=3.0",
        # Statistics / ecology
        "scipy>=1.17.1,<2",
        "scikit-learn>=1.9.1,<2",
        "scikit-bio>=0.7.2,<0.8",
        "statsmodels>=0.14.6",
        "pymannkendall>=1.4.3",
        # Plotting
        "plotly>=6.5.2,<7",
        "kaleido>=1.2.0,<2",
        "matplotlib>=3.10.8,<4",
        "matplotlib-venn>=1.1.2",
        "pycirclize>=1.10.1",
        # Geodata / GBIF
        "geopandas>=1.1.4,<2",
        "shapely>=2.1.2,<3",
        "pygbif>=0.6.6",
        # Utilities
        "requests>=2.32.5",
        "psutil>=7.2.2",
        "tqdm>=4.67.3",
        "update_checker>=1.0.0",
        "GitPython>=3.1.46",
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
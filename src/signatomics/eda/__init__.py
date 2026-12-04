"""Exploration of the analysis table (exploratory data analysis, EDA): look before you test.

Made with ``signatomics.olink.to_wide`` (one row per sample, one column per protein). Nothing is
tested here; the charts show the data.

- ``plot_pca``       principal component analysis (unsupervised): every sample as a dot on the first
                     two components, coloured by a column of your sample information
- ``pca``            the numbers behind it: scores, loadings and the share of variation per component
- ``plot_proteins``  one panel per protein, the groups side by side: box plots, violins, or split
                     violins (two groups, one half each)
"""

from .pca import PCAResult, pca, plot_pca
from .proteins import plot_proteins

__all__ = ["pca", "plot_pca", "plot_proteins", "PCAResult"]

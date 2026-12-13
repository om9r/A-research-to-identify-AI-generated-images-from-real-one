import numpy as np

from sklearn.base import (
    BaseEstimator,
    TransformerMixin
)


class MissingnessFilter(
    BaseEstimator,
    TransformerMixin
):

    def __init__(self, threshold=0.2):
        self.threshold = threshold

    def fit(self, X, y=None):

        X = np.asarray(X, dtype=float)

        missing_fraction = np.isnan(X).mean(
            axis=0
        )

        self.keep_ = (
            missing_fraction <= self.threshold
        )

        if not self.keep_.any():
            raise ValueError(
                "No features passed missingness filtering"
            )

        return self

    def transform(self, X):

        X = np.asarray(X, dtype=float)

        return X[:, self.keep_]
    
from sklearn.decomposition import PCA


class AdaptivePCA(
    BaseEstimator,
    TransformerMixin
):

    def __init__(
        self,
        max_components=10,
        random_state=42
    ):
        self.max_components = max_components
        self.random_state = random_state

    def fit(self, X, y=None):

        n_components = min(
            self.max_components,
            X.shape[0] - 1,
            X.shape[1]
        )

        if n_components < 1:
            raise ValueError(
                "Insufficient data for PCA"
            )

        self.pca_ = PCA(
            n_components=n_components,
            svd_solver="randomized",
            random_state=self.random_state
        )

        self.pca_.fit(X)

        return self

    def transform(self, X):
        return self.pca_.transform(X)
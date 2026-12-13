import pandas as pd
import numpy as np

from pathlib import Path

from sksurv.util import Surv
from sklearn.model_selection import (
    train_test_split,
    StratifiedKFold,
    GridSearchCV
)

ROOT = Path(__file__).resolve().parents[1]

c = pd.read_csv(
    ROOT / "data/processed/clinical.csv",
    index_col=0
)

r = pd.read_csv(
    ROOT / "data/processed/rna.csv",
    index_col=0
)

p = pd.read_csv(
    ROOT / "data/processed/rppa.csv",
    index_col=0
)

assert c.index.equals(r.index)
assert c.index.equals(p.index)

r = r.add_prefix("rna_")
p = p.add_prefix("rppa_")

X = pd.concat(
    [c[["age", "stage"]], r, p],
    axis=1
)

y = Surv.from_arrays(
    event=c["event"].astype(bool),
    time=c["time"]
)

tr, te = train_test_split(
    np.arange(len(c)),
    test_size=0.2,
    random_state=42,
    stratify=c["event"]
)

X_train = X.iloc[tr]
X_test = X.iloc[te]

y_train = y[tr]
y_test = y[te]

print("Training patients:", len(tr))
print("Testing patients:", len(te))

print("Training deaths:", y_train["event"].sum())
print("Testing deaths:", y_test["event"].sum())


from sklearn.pipeline import make_pipeline
from sklearn.impute import SimpleImputer
from sklearn.feature_selection import VarianceThreshold

from sklearn.preprocessing import (
    StandardScaler,
    OneHotEncoder
)

from sklearn.compose import ColumnTransformer

from preprocessing import (
    MissingnessFilter,
    AdaptivePCA
)


def molecular_pipeline():

    return make_pipeline(

        MissingnessFilter(threshold=0.2),

        SimpleImputer(strategy="median"),

        VarianceThreshold(),

        StandardScaler(),

        AdaptivePCA(max_components=10),

        StandardScaler()
    )


from sksurv.linear_model import (
    CoxPHSurvivalAnalysis
)


def build_model(parts, alpha=1.0):

    transformers = []

    if "clinical" in parts:

        transformers.extend([
            (
                "age",
                StandardScaler(),
                ["age"]
            ),
            (
                "stage",
                OneHotEncoder(
                    handle_unknown="ignore",
                    drop="first",
                    sparse_output=False
                ),
                ["stage"]
            )
        ])

    if "rna" in parts:

        transformers.append(
            (
                "rna",
                molecular_pipeline(),
                list(r.columns)
            )
        )

    if "rppa" in parts:

        transformers.append(
            (
                "rppa",
                molecular_pipeline(),
                list(p.columns)
            )
        )

    preprocessing = ColumnTransformer(
        transformers
    )

    return make_pipeline(

        preprocessing,

        CoxPHSurvivalAnalysis(
            alpha=alpha,
            ties="efron",
            n_iter=200
        )
    )


experiments = {
    "clinical": ["clinical"],
    "rna": ["rna"],
    "rppa": ["rppa"],
    "rna+rppa": ["rna", "rppa"],
    "clinical+rna": ["clinical", "rna"],
    "clinical+rna+rppa": [
        "clinical", "rna", "rppa"
    ]
}


cv = StratifiedKFold(
    n_splits=4,
    shuffle=True,
    random_state=42
)

folds = list(
    cv.split(
        X_train,
        y_train["event"]
    )
)


from sksurv.metrics import (
    concordance_index_censored
)

from joblib import Memory

memory = Memory(
    location=ROOT / ".cache",
    verbose=0
)

rows = []
predictions = pd.DataFrame(
    index=X_test.index
)

fitted_models = {}

for name, parts in experiments.items():

    print(f"\nTraining {name}")

    model = build_model(parts)

    model.memory = memory

    search = GridSearchCV(
        estimator=model,

        param_grid={
            "coxphsurvivalanalysis__alpha": [
                0.1, 1, 10, 100
            ]
        },

        cv=folds,

        n_jobs=1,

        error_score="raise"
    )

    search.fit(X_train, y_train)

    fitted_models[name] = search.best_estimator_

    rows.append({
        "model": name,
        "best_alpha": search.best_params_[
            "coxphsurvivalanalysis__alpha"
        ],
        "cv_c_index": search.best_score_
    })

    print("Best parameters:", search.best_params_)
    print("CV C-index:", search.best_score_)

    
for row in rows:

    name = row["model"]

    model = fitted_models[name]

    risk = model.predict(X_test)

    c_index = concordance_index_censored(
        y_test["event"],
        y_test["time"],
        risk
    )[0]

    row["test_c_index"] = c_index

    predictions[name] = risk

    print(name, c_index)

metrics = pd.DataFrame(rows)

metrics.to_csv(
    ROOT / "results/metrics.csv",
    index=False
)

predictions["time"] = y_test["time"]

predictions["event"] = (
    y_test["event"].astype(int)
)

predictions.to_csv(
    ROOT / "results/predictions.csv"
)

print(metrics)




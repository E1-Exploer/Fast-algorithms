import numpy as np
from sklearn.ensemble import BaggingRegressor
from sklearn.linear_model import Ridge

from celloraclefast import generate_bagging_schedule
from celloraclefast.sampling import first_seen_feature_order


def test_schedule_matches_sklearn_bagging():
    rng = np.random.RandomState(10)
    X = rng.normal(size=(53, 11)).astype(np.float32)
    y = rng.normal(size=53).astype(np.float32)
    model = BaggingRegressor(
        estimator=Ridge(alpha=1, solver="auto", random_state=123),
        n_estimators=17,
        bootstrap=True,
        max_features=0.8,
        random_state=123,
        n_jobs=1,
    ).fit(X, y)

    schedule = generate_bagging_schedule(53, 11, 17)
    np.testing.assert_array_equal(
        schedule.features, np.stack(model.estimators_features_)
    )
    np.testing.assert_array_equal(schedule.samples, np.stack(model.estimators_samples_))


def test_first_seen_order_matches_python_scan():
    schedule = generate_bagging_schedule(40, 15, 11)
    seen: set[int] = set()
    expected: list[int] = []
    for row in schedule.features:
        for value in row:
            index = int(value)
            if index not in seen:
                seen.add(index)
                expected.append(index)
    np.testing.assert_array_equal(
        first_seen_feature_order(schedule), np.asarray(expected, dtype=np.int64)
    )

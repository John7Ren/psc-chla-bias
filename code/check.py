"""Compare eight regenerated tables with the separate reference tables."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parents[1]
tables = [
    "cutoffs.csv",
    "reference.csv",
    "central_medians.csv",
    "figure3_underestimation_tests.csv",
    "rates_three.csv",
    "tableS1.csv",
    "tableS2.csv",
    "tableS3.csv",
]

for name in tables:
    expected = pd.read_csv(root / "reference" / name)
    observed = pd.read_csv(root / "results" / name)
    pd.testing.assert_frame_equal(observed, expected, check_dtype=False,
                                  check_exact=False, rtol=1e-6, atol=1e-8)
    print("Passed", name)

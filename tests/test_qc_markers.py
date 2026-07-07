import pandas as pd

from xenium_bglp.markers import add_module_scores, flag_candidates
from xenium_bglp.qc import compute_qc


def test_qc_and_candidate_flags():
    frame = pd.DataFrame([
        {"cell_id": "c1", "stage": "P0", "x": 0, "y": 0, "Sox9": 20, "Gfap": 15, "Mki67": 10, "Pcna": 10},
        {"cell_id": "c2", "stage": "P0", "x": 1, "y": 1, "Sox9": 1, "Gfap": 0, "Mki67": 0, "Pcna": 0},
        {"cell_id": "c3", "stage": "P6", "x": 2, "y": 2, "Sox9": 10, "Gfap": 10, "Mki67": 4, "Pcna": 4},
    ])
    genes = ["Sox9", "Gfap", "Mki67", "Pcna"]
    qc = compute_qc(frame, genes, min_counts=2, min_features=1)
    scored, _ = add_module_scores(qc, genes, {"astroglial": ["Sox9", "Gfap"], "proliferation": ["Mki67", "Pcna"]})
    flagged, thresholds = flag_candidates(scored, ["astroglial", "proliferation"], percentile=0)
    assert int(flagged["candidate_bglp"].sum()) >= 1
    assert not flagged.loc[flagged["cell_id"] == "c2", "candidate_bglp"].item()
    assert "astroglial" in thresholds

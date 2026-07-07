import pandas as pd

from xenium_bglp.differential import compare_stages


def test_stage_direction():
    rows = []
    for stage, stem, bg in [("P0", 20, 2), ("P6", 2, 20)]:
        for i in range(8):
            rows.append({
                "cell_id": f"{stage}_{i}", "stage": stage, "x": i, "y": i,
                "Nes": stem + i % 2, "Gdf10": bg + i % 2,
                "qc_pass": True, "candidate_bglp": True,
            })
    frame = pd.DataFrame(rows)
    result = compare_stages(frame, ["Nes", "Gdf10"], "P0", "P6", candidate_only=True)
    nes_fc = result.loc[result["gene"] == "Nes", "avg_log2FC"].item()
    gdf_fc = result.loc[result["gene"] == "Gdf10", "avg_log2FC"].item()
    assert nes_fc > 0
    assert gdf_fc < 0

import tempfile
import sys
import csv
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "script"))
from cohort_design import read_design, DESIGN
from cohort_count_matrix import combine

with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    manifest = ROOT / "cohort_samples.example.tsv"
    old = tmp / "HEK_WT_old_1.counts"
    old.write_text("g1\t10\ng2\t20\n__no_feature\t3\n")
    groups, samples = read_design(manifest, tmp)
    assert {k: len(v) for k, v in groups.items()} == {"HEK_2016":9,"HEK_2025":6,"Caki_WT_DKO":6}
    assert len(samples) == 21
    assert samples["HEK_WT_old_1"]["existing_count"] == str(old)
    assert samples["HEK_WT_1"]["existing_count"] is None
    assert all("old" in r["sample"] for r in groups["HEK_2016"] if r["condition"]=="WT")
    assert all("old" not in r["sample"] for r in groups["HEK_2025"])
    assert {r["sample"] for r in groups["Caki_WT_DKO"] if r["condition"]=="DKO"} == {"Caki_DKO_cl1","Caki_DKO_cl4","Caki_DKO_cl6"}
    assert all(r["existing_count"] is None for r in read_design(manifest,tmp,False)[1].values())
    other = tmp / "other.counts"
    other.write_text("g2\t40\ng1\t30\n__no_feature\t9\n")
    matrix = tmp / "matrix.tsv"
    combine([old, other], ["a", "b"], matrix)
    assert matrix.read_text() == "GeneID\ta\tb\ng1\t10\t30\ng2\t20\t40\n"
    other.write_text("g3\t10\n")
    try:
        combine([old, other], ["a", "b"], matrix)
    except ValueError:
        pass
    else:
        raise AssertionError("Gene sets mismatch not caught")
    bad=tmp/"bad.tsv"; bad.write_text(manifest.read_text().replace("HEK_2016\tWT\tHEK_WT_old_1", "HEK_2025\tWT\tHEK_WT_old_1"))
    try:
        read_design(bad,tmp)
    except ValueError:
        pass
    else:
        raise AssertionError("Cohort membership mismatch not caught")
print("PASS: cohort sizes, correct old/new WT, DKO clones, reuse controls, gene-key join, invalid design rejection")

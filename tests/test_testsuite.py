"""
Tests for the test-suite workflow: disjoint codebook, single-readout plan, and
the directly orderable working probes.

The order is built over the golden assembly fixture (two octopus transcripts on
bits 1-3 and 4-6), so the probes here are real ones and no external tool runs.
"""

import csv
import json
import shutil
from itertools import chain
from pathlib import Path

import polars as pl
import pytest
from click.testing import CliRunner

from mkprobes.cli import main
from mkprobes.codebook.codebook import ProbeSet
from mkprobes.codebook.finalconstruct import READOUTS
from mkprobes.starmap.starmap import test_splint_padlock as splint_padlock_pairs
from mkprobes.testsuite import (
    PHOSPHATE,
    build_order,
    check_disjoint,
    disjoint_codebook,
    max_targets,
    parse_dyes,
    readout_plan,
    working_probe,
)

FIXTURE = Path(__file__).parent / "data" / "assembly"
GOLDEN = json.loads((FIXTURE / "golden_oligos.json").read_text())


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


class TestCodebook:
    def test_no_bit_is_shared(self):
        codebook = disjoint_codebook([f"g{i}" for i in range(max_targets())])
        bits = list(chain.from_iterable(codebook.values()))
        assert len(bits) == len(set(bits)) == 48
        assert all(len(v) == 3 for v in codebook.values())

    def test_offset_moves_the_start(self):
        assert disjoint_codebook(["a"], offset=3) == {"a": [2, 10, 18]}

    def test_too_many_targets(self):
        with pytest.raises(ValueError, match="at most 16"):
            disjoint_codebook([f"g{i}" for i in range(17)])

    def test_duplicates_and_blank_names_refused(self):
        with pytest.raises(ValueError, match="more than once"):
            disjoint_codebook(["a", "a"])
        with pytest.raises(ValueError, match="reserved"):
            disjoint_codebook(["Blank-1"])

    def test_shared_bit_is_not_a_test_suite(self):
        with pytest.raises(ValueError, match="share readout 3"):
            check_disjoint({"a": [1, 2, 3], "b": [3, 4, 5]})


class TestReadoutPlan:
    def test_dyes_resolve_to_idt_codes(self):
        assert [d.code for d in parse_dyes("af488,Cy3,Cy5")] == ["/5Alex488N/", "/5Cy3/", "/5Cy5/"]
        assert [d.code for d in parse_dyes("Cy5", end="3")] == ["/3Cy5Sp/"]
        assert parse_dyes("Mine=/5ATTO590N/")[0].code == "/5ATTO590N/"

    @pytest.mark.parametrize("spec", ["nope", "", "Cy3,Cy3", "X=5Cy5"])
    def test_bad_dyes_refused(self, spec: str):
        with pytest.raises(ValueError):
            parse_dyes(spec)

    @pytest.mark.parametrize("n_dyes", [1, 2, 3, 4])
    def test_no_dye_or_readout_collides_within_a_round(self, n_dyes: int):
        dyes = parse_dyes("AF488,Cy3,Cy5,AF647")[:n_dyes]
        codebook = disjoint_codebook([f"g{i}" for i in range(16)])
        plan = readout_plan(codebook, dyes)
        assert len({e["readout_bit"] for e in plan}) == 16
        assert len({(e["round"], e["dye"]) for e in plan}) == 16
        for e in plan:
            assert e["readout_bit"] in codebook[e["target"]]
            assert sorted([e["readout_bit"], *e["spare_bits"]]) == codebook[e["target"]]

    def test_three_dyes_follow_the_panel_channels(self):
        # Readouts 1-8, 9-16 and 17-24 are the three channels of a full panel.
        plan = readout_plan(disjoint_codebook(["a", "b", "c", "d"]), parse_dyes("AF488,Cy3,Cy5"))
        assert [(e["readout_bit"], e["dye"], e["round"]) for e in plan] == [
            (1, "AF488", 1), (10, "Cy3", 1), (19, "Cy5", 1), (4, "AF488", 2),
        ]  # fmt: skip


@pytest.fixture(scope="module")
def order(tmp_path_factory: pytest.TempPathFactory):
    work = tmp_path_factory.mktemp("testsuite") / "panel"
    shutil.copytree(FIXTURE, work)
    probeset = ProbeSet(**json.loads((work / "manifest.json").read_text())[0])
    return build_order(work, probeset, dyes=parse_dyes("AF488,Cy3,Cy5"), skip_repeatmasker=True)


class TestOrder:
    def test_working_probe_is_the_digest_product(self):
        pad = working_probe(GOLDEN["padlockcons"][0])
        assert pad.upper() in GOLDEN["padlockcons"][0].upper()
        assert pad.startswith("C") and pad.endswith("G")  # the KpnI and BamHI scars
        assert "GGTACC" not in pad and "GGATCC" not in pad

    def test_probes_match_the_assembled_pool(self, order):
        probes: pl.DataFrame = order["probes"]
        assembled = pl.read_parquet(order["files"]["probes"].parents[1] / "generated" / "golden.parquet")
        assert probes["padlock"].to_list() == [working_probe(s) for s in assembled["padlockcons"]]
        assert probes["splint"].to_list() == [working_probe(s) for s in assembled["splintcons"]]
        # Six pairs per target, and none repeated: the golden pool pads a thin
        # target by repeating its probes, which a direct order has no use for.
        assert probes["name"].n_unique() == len(probes) == 12
        assert probes["padlock"][:6].to_list() == [working_probe(s) for s in GOLDEN["padlockcons"][:6]]

    def test_pairs_circularise(self, order):
        for splint, padlock in order["probes"].select("splint", "padlock").iter_rows():
            assert splint_padlock_pairs(splint, padlock, lengths=(6, 6))

    def test_padlocks_carry_only_their_own_readouts(self, order):
        for bits, padlock in order["probes"].select("bits", "padlock").iter_rows():
            found = {b for b, seq in READOUTS.items() if seq.upper() in padlock}
            assert found == set(bits)

    def test_opool_sheet(self, order):
        rows = read_csv(order["files"]["opools"])
        assert set(rows[0]) == {"Pool name", "Sequence"}
        pools = {r["Pool name"] for r in rows}
        assert pools == {"golden_Och.687.1", "golden_Och.958.1"}
        assert len(rows) == 2 * len(order["probes"])
        padlocks = [r["Sequence"] for r in rows if r["Sequence"].startswith(PHOSPHATE)]
        assert sorted(p.removeprefix(PHOSPHATE) for p in padlocks) == sorted(order["probes"]["padlock"])
        for r in rows:
            assert set(r["Sequence"].removeprefix(PHOSPHATE)) <= set("ACGT")

    def test_readout_sheet_reads_one_bit_per_target(self, order):
        rows = read_csv(order["files"]["readouts"])
        plan = read_csv(order["files"]["plan"])
        assert len(rows) == len(plan) == 2
        for row, entry in zip(rows, plan):
            # The detection oligo carries the table sequence itself.
            assert READOUTS[int(entry["readout_bit"])].upper() in row["Sequence"]
            assert row["Sequence"].startswith("/5")
            target_padlocks = order["probes"].filter(pl.col("target") == entry["target"])["padlock"]
            other_padlocks = order["probes"].filter(pl.col("target") != entry["target"])["padlock"]
            assert all(entry["readout_seq"] in p for p in target_padlocks)
            assert not any(entry["readout_seq"] in p for p in other_padlocks)
        assert len({e["dye"] for e in plan}) == 2

    def test_provenance_written(self, order):
        record = json.loads(order["files"]["provenance"].read_text())
        assert record["stage"] == "test-suite"
        assert record["n_probe_pairs"] == len(order["probes"])


class TestCli:
    def test_init_then_order(self, tmp_path: Path, flat):
        targets = tmp_path / "targets.txt"
        targets.write_text("Och.687.1\nOch.958.1\n")
        project = tmp_path / "trial"
        runner = CliRunner()
        result = runner.invoke(
            main, ["test-suite", "init", str(project), "-g", str(targets), "-s", "octopus", "--n-probes", "6"]
        )
        assert result.exit_code == 0, result.output
        codebook = json.loads((project / "codebook.json").read_text())
        assert codebook == {"Och.687.1": [1, 9, 17], "Och.958.1": [2, 10, 18]}
        assert json.loads((project / "manifest.json").read_text())[0]["n_probes"] == 6

        # Stand in for run-panel: the fixture's constructs, under this codebook's
        # filenames. Their padlocks carry other bits, which `order` must refuse.
        (project / "output").mkdir()
        for src in (FIXTURE / "output").glob("*.parquet"):
            target = src.name.split("_final_")[0]
            bits = ",".join(map(str, codebook[target]))
            shutil.copy(src, project / "output" / f"{target}_final_BamHIKpnI_{bits}.parquet")
        result = runner.invoke(main, ["test-suite", "order", str(project / "manifest.json"), "--skip-repeatmasker"])
        assert result.exit_code != 0
        assert "gives to no target" in flat(result.output)

    def test_order_on_the_fixture(self, tmp_path: Path, flat):
        work = tmp_path / "panel"
        shutil.copytree(FIXTURE, work)
        result = CliRunner().invoke(
            main,
            ["test-suite", "order", str(work / "manifest.json"), "--skip-repeatmasker", "--pooling", "split",
             "--dyes", "Cy3,Cy5", "--dye-end", "3"],
        )  # fmt: skip
        assert result.exit_code == 0, result.output
        pools = {r["Pool name"] for r in read_csv(work / "testsuite" / "golden_opools.csv")}
        assert pools == {
            "golden_Och.687.1_splint", "golden_Och.687.1_padlock",
            "golden_Och.958.1_splint", "golden_Och.958.1_padlock",
        }  # fmt: skip
        readouts = read_csv(work / "testsuite" / "golden_readouts_idt.csv")
        assert [r["Sequence"][-8:] for r in readouts] == ["/3Cy3Sp/", "/3Cy5Sp/"]

    def test_order_refuses_a_combinatorial_codebook(self, tmp_path: Path, flat):
        work = tmp_path / "panel"
        shutil.copytree(FIXTURE, work)
        (work / "codebook.json").write_text(json.dumps({"Och.687.1": [1, 2, 3], "Och.958.1": [3, 4, 5]}))
        result = CliRunner().invoke(main, ["test-suite", "order", str(work / "manifest.json")])
        assert result.exit_code != 0
        assert "share readout 3" in flat(result.output)

    def test_init_needs_a_species(self, tmp_path: Path, flat):
        targets = tmp_path / "targets.txt"
        targets.write_text("a\n")
        result = CliRunner().invoke(main, ["test-suite", "init", str(tmp_path / "p"), "-g", str(targets)])
        assert result.exit_code != 0
        assert "--species" in flat(result.output)

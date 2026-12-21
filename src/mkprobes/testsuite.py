"""
SOLAR test suite: a handful of targets, ordered directly, read one bit each.

A full panel is ordered as an array-synthesised pool that has to be amplified
and digested before it can be used, and its targets are decoded
combinatorially. Neither suits the first experiments in a new species, where
the questions are about the chemistry: does the padlock circularise, does RCA
work in this tissue, how bright is a readout. This module builds the small
panel for that:

- `init` writes a codebook in which no two targets share a readout bit, so
  each target is identified by a single readout probe, plus the manifest that
  `run-panel` designs under.
- `order` builds the same splint and padlock the full pool yields after its
  KpnI/BamHI digest - the working probes, base for base - and writes them as
  IDT oPools, one per target, with the padlock 5'-phosphorylated. It also
  picks one readout per target and writes the dye-conjugated detection oligos
  to order, with no readout and no dye shared within an imaging round.

Probe design itself is unchanged: the targets go through `mkprobes run-panel`
exactly as a full panel's do, and the constructs come from `assembly.run`.

CLI: ``mkprobes test-suite {init|order}``.
"""

import csv
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import polars as pl
import rich_click as click
from Bio import Seq
from Bio.Restriction import BamHI, KpnI  # type: ignore
from loguru import logger

from .codebook.codebook import ProbeSet, hash_codebook_file
from .codebook.finalconstruct import READOUTS
from .codebook.generate import ORDER
from .starmap.starmap import test_splint_padlock
from .utils.provenance import encode, provenance_record
from .utils.sequtils import reverse_complement as rc

#: Readouts stitched onto every padlock. Fixed by the construct step.
BITS_PER_TARGET = 3
#: Probe pairs per target. A test needs enough for a bright amplicon cluster,
#: not the depth of a production panel.
DEFAULT_N_PROBES = 16
DEFAULT_DYES = ("AF488", "Cy3", "Cy5")
PHOSPHATE = "/5Phos/"

# IDT modification codes, by the end of the oligo the dye goes on. `--dyes`
# also takes NAME=CODE for anything not listed here.
DYES: dict[str, dict[str, str]] = {
    "AF488": {"5": "/5Alex488N/", "3": "/3AlexF488N/"},
    "AF546": {"5": "/5Alex546N/", "3": "/3AlexF546N/"},
    "AF647": {"5": "/5Alex647N/", "3": "/3AlexF647N/"},
    "ATTO565": {"5": "/5ATTO565N/", "3": "/3ATTO565N/"},
    "Cy3": {"5": "/5Cy3/", "3": "/3Cy3Sp/"},
    "Cy5": {"5": "/5Cy5/", "3": "/3Cy5Sp/"},
}

READOUT_NAMES: dict[int, str] = {
    row["id"]: row["name"]
    for row in pl.read_csv(Path(__file__).parent / "codebook" / "readout_ref_filtered.csv").to_dicts()
}


# --------------------------------------------------------------------------
# Codebook


def max_targets(offset: int = 0) -> int:
    """How many targets fit when each takes three readouts of its own."""
    return (len(ORDER) - offset) // BITS_PER_TARGET


def disjoint_codebook(targets: list[str], offset: int = 0) -> dict[str, list[int]]:
    """
    A codebook in which no readout bit is shared between targets.

    Targets take consecutive triplets of the readout order, starting at bit
    position `offset`. That order interleaves the three imaging channels of a
    full panel, so within the first 24 readouts each triplet is one imaging
    round: one readout per channel.
    """
    if not targets:
        raise ValueError("The target list is empty.")
    if duplicated := sorted({t for t in targets if targets.count(t) > 1}):
        raise ValueError(f"Target(s) listed more than once: {', '.join(duplicated)}.")
    if reserved := [t for t in targets if t.startswith("Blank")]:
        raise ValueError(f"Target names starting with 'Blank' are reserved: {', '.join(reserved)}.")
    if not 0 <= offset < len(ORDER):
        raise ValueError(f"offset must be 0 to {len(ORDER) - 1}, got {offset}.")
    if len(targets) > (limit := max_targets(offset)):
        raise ValueError(
            f"{len(targets)} targets need {len(targets) * BITS_PER_TARGET} readouts of their own, "
            f"but only {len(ORDER) - offset} are left from offset {offset}: at most {limit} "
            "targets. A test suite is a handful of genes; drop some, or lower the offset."
        )
    return {
        target: sorted(ORDER[offset + i * BITS_PER_TARGET : offset + (i + 1) * BITS_PER_TARGET])
        for i, target in enumerate(targets)
    }


def check_disjoint(codebook: dict[str, list[int]]) -> None:
    """Raises unless every target's bits are its own, which is what makes one readout enough."""
    owner: dict[int, str] = {}
    for target, bits in codebook.items():
        for bit in bits:
            if bit in owner:
                raise ValueError(
                    f"{target} and {owner[bit]} share readout {bit}, so a single readout cannot "
                    "tell them apart. This is not a test-suite codebook; make one with "
                    "`mkprobes test-suite init`."
                )
            owner[bit] = target


# --------------------------------------------------------------------------
# Readout probes


@dataclass(frozen=True)
class Dye:
    name: str
    code: str


def parse_dyes(spec: str, end: str = "5") -> list[Dye]:
    """
    `AF488,Cy3,Cy5` to dyes with their IDT codes for the chosen end.

    An entry may also be `NAME=/code/` to order a dye this table does not list.
    """
    dyes: list[Dye] = []
    for entry in (e.strip() for e in spec.split(",")):
        if not entry:
            continue
        if "=" in entry:
            name, code = (part.strip() for part in entry.split("=", 1))
            if not re.fullmatch(r"/[^/]+/", code):
                raise ValueError(f"{entry!r}: an IDT modification code is written between slashes, like /5Cy5/.")
            dyes.append(Dye(name, code))
            continue
        match = next((known for known in DYES if known.lower() == entry.lower()), None)
        if match is None:
            raise ValueError(
                f"Unknown dye {entry!r}. Known: {', '.join(DYES)}. For any other, give its IDT "
                "code as NAME=/code/."
            )
        dyes.append(Dye(match, DYES[match][end]))
    if not dyes:
        raise ValueError("At least one dye is needed.")
    if len({d.name for d in dyes}) != len(dyes):
        raise ValueError(f"Each dye can be listed once: {spec}.")
    return dyes


def readout_plan(codebook: dict[str, list[int]], dyes: list[Dye]) -> list[dict[str, Any]]:
    """
    One readout probe per target: which bit, which dye, which imaging round.

    Target *i* is imaged in round `i // len(dyes)` with dye `i % len(dyes)`, so
    a round never holds two targets in one channel and every target has a
    readout of its own. The bit read is the one at that dye's position in the
    target's triplet, which for three dyes follows the channel a full panel
    images that readout in.
    """
    check_disjoint(codebook)
    plan: list[dict[str, Any]] = []
    for i, (target, bits) in enumerate(codebook.items()):
        if len(bits) != BITS_PER_TARGET:
            raise ValueError(f"{target} has {len(bits)} bits; every padlock carries {BITS_PER_TARGET}.")
        ordered = sorted(bits, key=ORDER.index)
        channel = i % len(dyes)
        primary = ordered[channel % BITS_PER_TARGET]
        plan.append(
            {
                "target": target,
                "round": i // len(dyes) + 1,
                "dye": dyes[channel].name,
                "dye_code": dyes[channel].code,
                "readout_bit": primary,
                "readout_name": READOUT_NAMES[primary],
                "readout_seq": READOUTS[primary].upper(),
                "spare_bits": [b for b in ordered if b != primary],
            }
        )
    return plan


def readout_oligo(seq: str, dye: Dye) -> str:
    """The detection oligo as IDT takes it: the table sequence with the dye on the code's end."""
    return dye.code + seq if dye.code.startswith("/5") else seq + dye.code


# --------------------------------------------------------------------------
# Working probes


def working_probe(oligo: str) -> str:
    """
    What the KpnI/BamHI double digest releases from a pool oligo.

    The pool oligo is the working probe between two primer handles; this is the
    molecule that goes on the tissue, and so the one to order directly.
    """
    after_kpni = KpnI.catalyze(Seq.Seq(oligo.upper()))
    if len(after_kpni) != 2:
        raise ValueError(f"Expected one KpnI site, found {len(after_kpni) - 1}: {oligo}")
    after_bamhi = BamHI.catalyze(after_kpni[1])
    if len(after_bamhi) != 2:
        raise ValueError(f"Expected one BamHI site, found {len(after_bamhi) - 1}: {oligo}")
    return str(after_bamhi[0])


def readouts_on(padlock: str) -> set[int]:
    """Every readout from the table present on a padlock, on either strand."""
    padlock = padlock.upper()
    return {bit for bit, seq in READOUTS.items() if seq.upper() in padlock or rc(seq.upper()) in padlock}


def working_probes(assembled: pl.DataFrame, codebook: dict[str, list[int]]) -> pl.DataFrame:
    """
    Digests assembled pool oligos down to working probes, one row per pair.

    Every pair is checked as the molecule that will be ordered: the splint
    templates both ends of its padlock, and the padlock carries its own
    target's three readouts and no other. Raised, not asserted, because these
    guard what gets synthesised.
    """
    by_bits = {tuple(sorted(bits)): target for target, bits in codebook.items()}
    code_cols = [f"code{i + 1}" for i in range(BITS_PER_TARGET)]
    rows: list[dict[str, Any]] = []
    seen: set[str] = set()
    for row in assembled.select("name", *code_cols, "splintcons", "padlockcons").iter_rows(named=True):
        # Assembly repeats the probes of a thin target to keep it from dropping
        # out of an amplified pool. Ordered directly, a repeat buys nothing.
        if row["name"] in seen:
            continue
        seen.add(row["name"])
        bits = tuple(sorted(row[c] for c in code_cols))
        target = by_bits.get(bits)
        if target is None:
            raise ValueError(f"Probe {row['name']} carries bits {bits}, which the codebook gives to no target.")
        splint, padlock = working_probe(row["splintcons"]), working_probe(row["padlockcons"])
        if not test_splint_padlock(splint, padlock, lengths=(6, 6)):
            raise ValueError(
                f"Probe {row['name']}: the splint does not template the padlock's ends, so it "
                f"could not be circularised.\n  splint:  {splint}\n  padlock: {padlock}"
            )
        if (found := readouts_on(padlock)) != set(bits):
            raise ValueError(
                f"Probe {row['name']} should carry readouts {sorted(bits)} but carries "
                f"{sorted(found)}; another target's readout probe would light it up."
            )
        rows.append({"target": target, "name": row["name"], "bits": list(bits), "splint": splint, "padlock": padlock})
    return pl.DataFrame(
        rows,
        schema={"target": pl.Utf8, "name": pl.Utf8, "bits": pl.List(pl.Int64), "splint": pl.Utf8, "padlock": pl.Utf8},
    )


def _pool_name(*parts: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "-", "_".join(parts))


def opool_rows(probes: pl.DataFrame, name: str, pooling: str = "gene") -> list[tuple[str, str]]:
    """
    (pool name, sequence) rows in IDT's oPool upload layout.

    `gene` puts a target's splints and padlocks in one pool; `split` gives each
    kind its own, for when the two are titrated against each other.
    """
    rows: list[tuple[str, str]] = []
    for row in probes.iter_rows(named=True):
        both = pooling == "gene"
        rows.append((_pool_name(name, row["target"], *([] if both else ["splint"])), row["splint"]))
        rows.append((_pool_name(name, row["target"], *([] if both else ["padlock"])), PHOSPHATE + row["padlock"]))
    # IDT reads a pool as a contiguous block of rows.
    return sorted(rows, key=lambda r: r[0])


def _write_csv(path: Path, header: list[str], rows: list[Any]) -> None:
    with path.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(header)
        writer.writerows(rows)


def build_order(
    path: Path,
    probeset: ProbeSet,
    *,
    dyes: list[Dye],
    pooling: str = "gene",
    scale: str = "100nm",
    purification: str = "HPLC",
    rm_species: str | None = None,
    skip_repeatmasker: bool = False,
) -> dict[str, Any]:
    """
    Builds one probe set's order under `<path>/testsuite/`.

    `path` is the directory holding the codebook and `output/`. Returns the
    plan, the probes and the files written.
    """
    from . import assembly

    codebook = probeset.load_codebook(path)
    plan = readout_plan(codebook, dyes)

    n = probeset.n_probes if isinstance(probeset.n_probes, int) else DEFAULT_N_PROBES
    assembled = assembly.run(
        path, probeset, n=n, toolow=1, low=n, rm_species=rm_species, skip_repeatmasker=skip_repeatmasker
    )
    probes = working_probes(assembled, codebook)

    counts = dict(probes.group_by("target").len().iter_rows())
    if missing := [t for t in codebook if t not in counts]:
        raise ValueError(
            f"No probes for {', '.join(missing)}. Check `mkprobes run-panel ... --list-failed`, "
            "or take the target out of the codebook."
        )
    for entry in plan:
        entry["n_pairs"] = counts[entry["target"]]
        if entry["n_pairs"] < n:
            logger.warning(f"{entry['target']} has {entry['n_pairs']} probe pairs, fewer than the {n} asked for.")

    out = path / "testsuite"
    out.mkdir(exist_ok=True, parents=True)
    files = {
        "opools": out / f"{probeset.name}_opools.csv",
        "readouts": out / f"{probeset.name}_readouts_idt.csv",
        "plan": out / f"{probeset.name}_plan.csv",
        "probes": out / f"{probeset.name}_probes.parquet",
        "provenance": out / f"{probeset.name}.provenance.json",
    }

    _write_csv(files["opools"], ["Pool name", "Sequence"], opool_rows(probes, probeset.name, pooling))
    _write_csv(
        files["readouts"],
        ["Name", "Sequence", "Scale", "Purification"],
        [
            (
                _pool_name(e["readout_name"], e["dye"]),
                readout_oligo(e["readout_seq"], Dye(e["dye"], e["dye_code"])),
                scale,
                purification,
            )
            for e in plan
        ],
    )
    _write_csv(
        files["plan"],
        ["target", "round", "dye", "readout_bit", "readout_name", "readout_seq", "spare_bits", "n_pairs"],
        [
            (
                e["target"], e["round"], e["dye"], e["readout_bit"], e["readout_name"], e["readout_seq"],
                " ".join(map(str, e["spare_bits"])), e["n_pairs"],
            )
            for e in plan
        ],
    )

    record = provenance_record(
        stage="test-suite",
        probeset=probeset.model_dump(),
        codebook_hash=hash_codebook_file(probeset.codebook_path(path)),
        n_probe_pairs=len(probes),
        dyes={d.name: d.code for d in dyes},
        pooling=pooling,
        readouts={e["target"]: e["readout_bit"] for e in plan},
    )
    probes.write_parquet(files["probes"], metadata=encode(record))
    files["provenance"].write_text(json.dumps(record, indent=2, default=str) + "\n")
    return {"plan": plan, "probes": probes, "files": files}


# --------------------------------------------------------------------------
# CLI


@click.group("test-suite")
def test_suite():
    """Design a small, directly orderable probe set for working out the assay in a new species.

    A few targets, each with readouts no other target shares, so one readout
    probe identifies each. `init` writes the codebook and manifest; after
    `mkprobes run-panel`, `order` writes IDT oPools of ready-to-use splints and
    5'-phosphorylated padlocks, and the dye-labelled readout probes to go with
    them.
    """


# fmt: off
@test_suite.command("init")
@click.argument("project", type=click.Path(file_okay=False, path_type=Path))
@click.option("--targets", "-g", required=True, type=click.Path(exists=True, dir_okay=False, path_type=Path),
              help="Transcript IDs to test, one per line, as `convert-to-transcripts` writes them.")
@click.option("--species", "-s", type=str, default=None, help="Species name, as in the dataset. Required unless --like is given.")
@click.option("--like", type=click.Path(exists=True, dir_okay=False, path_type=Path), default=None,
              help="An existing manifest for this species: its species and design settings are copied.")
@click.option("--n-probes", type=int, default=DEFAULT_N_PROBES, show_default=True, help="Probe pairs to order per target.")
@click.option("--bcidx", type=int, default=0, show_default=True, help="Header/footer pair to build against.")
@click.option("--offset", type=int, default=0, show_default=True,
              help="Bit position the test suite's readouts start at; raise it to avoid readouts already in use.")
@click.option("--force", is_flag=True, help="Overwrite files that already exist.")
# fmt: on
def init_cli(
    project: Path,
    targets: Path,
    species: str | None,
    like: Path | None,
    n_probes: int,
    bcidx: int,
    offset: int,
    force: bool,
):
    """Write a test-suite codebook and manifest into PROJECT.

    Each target takes three readouts that no other target uses. The targets
    are then designed with `mkprobes run-panel`, like any panel.
    """
    from .init_project import check_manifest, manifest_stub
    from .utils.targets import read_target_list

    if n_probes < 1:
        raise click.BadParameter("must be at least 1.", param_hint="--n-probes")
    template: ProbeSet | None = None
    if like is not None:
        try:
            template = ProbeSet.from_manifest(like)[0]
        except Exception as e:
            raise click.ClickException(f"{like} is not a valid manifest: {e}") from e
    species = species or (template.species if template else None)
    if species is None:
        raise click.UsageError("Give --species, or --like with a manifest to copy it from.")

    try:
        codebook = disjoint_codebook(read_target_list(targets), offset)
    except ValueError as e:
        raise click.ClickException(str(e)) from e

    manifest = manifest_stub(project.name, species, bcidx, n_probes=n_probes, offset=offset)
    if template is not None:
        # Only what the template sets; the rest stay this species' defaults.
        manifest[0]["design"].update(template.design.explicit())

    files = {
        "codebook.json": json.dumps(codebook, indent=2) + "\n",
        "manifest.json": json.dumps(manifest, indent=2) + "\n",
    }
    existing = [name for name in files if (project / name).exists()]
    if existing and not force:
        raise click.ClickException(
            f"{project} already contains {', '.join(existing)}. Pass --force to overwrite, or choose another directory."
        )
    project.mkdir(parents=True, exist_ok=True)
    for name, content in files.items():
        (project / name).write_text(content)
    try:
        check_manifest(project / "manifest.json")
    except ValueError as e:
        raise click.ClickException(str(e)) from e

    for target, bits in codebook.items():
        click.echo(f"{target}: readouts {', '.join(f'{b} ({READOUT_NAMES[b]})' for b in bits)}")
    click.echo(
        f"\nTest suite ready at {project}/ with {len(codebook)} target(s). Next:\n"
        f"  mkprobes run-panel <dataset> {project / 'codebook.json'}\n"
        f"  mkprobes test-suite order {project / 'manifest.json'}"
    )


# fmt: off
@test_suite.command("order")
@click.argument("manifest", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--dyes", type=str, default=",".join(DEFAULT_DYES), show_default=True,
              help=f"Dyes the readout probes cycle through, in channel order. Known: {', '.join(DYES)}; "
              "any other as NAME=/IDT code/.")
@click.option("--dye-end", type=click.Choice(("5", "3")), default="5", show_default=True,
              help="Which end of the readout probe carries the dye.")
@click.option("--pooling", type=click.Choice(("gene", "split")), default="gene", show_default=True,
              help="`gene`: one oPool per target. `split`: separate splint and padlock oPools per target.")
@click.option("--scale", type=str, default="100nm", show_default=True, help="Synthesis scale for the readout probes.")
@click.option("--purification", type=str, default="HPLC", show_default=True, help="Purification for the readout probes.")
@click.option("--rm-species", type=str, default=None, help="RepeatMasker taxon, as for `assemble gen`.")
@click.option("--skip-repeatmasker", is_flag=True, help="Do not run RepeatMasker.")
# fmt: on
def order_cli(
    manifest: Path,
    dyes: str,
    dye_end: str,
    pooling: str,
    scale: str,
    purification: str,
    rm_species: str | None,
    skip_repeatmasker: bool,
):
    """Write the IDT order for a test suite: probe oPools and readout probes.

    Run after `mkprobes run-panel`. The splints and padlocks are the working
    probes a full pool yields after its KpnI/BamHI digest, so they need no
    amplification or digestion; padlocks carry a 5' phosphate for ligation.
    Output goes to `testsuite/` beside the codebook.
    """
    from .init_project import check_manifest

    try:
        probesets = check_manifest(manifest)
        dye_list = parse_dyes(dyes, dye_end)
        for probeset in probesets:
            check_disjoint(probeset.load_codebook(manifest.parent))
    except ValueError as e:
        raise click.ClickException(str(e)) from e

    for probeset in probesets:
        path = (manifest.parent / probeset.codebook).parent
        result = build_order(
            path,
            probeset,
            dyes=dye_list,
            pooling=pooling,
            scale=scale,
            purification=purification,
            rm_species=rm_species,
            skip_repeatmasker=skip_repeatmasker,
        )
        click.echo(f"\n{probeset.name}: {len(result['probes'])} probe pairs")
        for e in result["plan"]:
            click.echo(
                f"  round {e['round']}  {e['dye']:<8} readout {e['readout_bit']:>2} ({e['readout_name']})  "
                f"{e['target']}  {e['n_pairs']} pairs"
            )
        for label in ("opools", "readouts", "plan"):
            click.echo(f"  {label}: {result['files'][label]}")

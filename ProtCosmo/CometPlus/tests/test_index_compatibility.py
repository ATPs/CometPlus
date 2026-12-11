#!/usr/bin/env python3
"""End-to-end index compatibility checks for CometPlus."""

import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import tempfile
import unittest
import xml.etree.ElementTree as ET


CURRENT_PRODUCER_VERSION = b"2026.03"
COMPATIBLE_VERSIONS = (b"2026.01", b"2099.99")
PEPTIDE = "MPEPTIDEK"
RESIDUE_MASS = {
    "A": 71.037114,
    "C": 103.009185,
    "D": 115.026943,
    "E": 129.042593,
    "F": 147.068414,
    "G": 57.021464,
    "H": 137.058912,
    "I": 113.084064,
    "K": 128.094963,
    "L": 113.084064,
    "M": 131.040485,
    "N": 114.042927,
    "P": 97.052764,
    "Q": 128.058578,
    "R": 156.101111,
    "S": 87.032028,
    "T": 101.047679,
    "V": 99.068414,
    "W": 186.079313,
    "Y": 163.063329,
}
WATER = 18.010565
PROTON = 1.007276


def run_command(binary, arguments, cwd, timeout=180):
    env = os.environ.copy()
    env["PATH"] = "/data/p/anaconda3/bin:/data/p/bin:" + env.get("PATH", "")
    return subprocess.run(
        [str(binary), *map(str, arguments)],
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
    )


def process_output(result):
    return result.stdout + result.stderr


def set_parameter(text, key, value):
    pattern = re.compile(r"(?m)^(\s*)" + re.escape(key) + r"\s*=.*$")
    replacement = rf"\g<1>{key} = {value}"
    updated, count = pattern.subn(replacement, text, count=1)
    if count == 0:
        enzyme_table = re.search(r"(?m)^\[COMET_ENZYME_INFO\]", text)
        insertion = f"{key} = {value}\n"
        if enzyme_table:
            return text[: enzyme_table.start()].rstrip() + "\n" + insertion + text[enzyme_table.start() :]
        return text.rstrip() + "\n" + insertion
    return updated


def make_params(template, path, database, version=None, cysteine_mod=None):
    text = template.read_text(encoding="utf-8")
    if version is not None:
        text, count = re.subn(
            r"(?m)^# comet_version .*\s*$",
            f"# comet_version {version} rev. 0",
            text,
            count=1,
        )
        if count != 1:
            raise AssertionError("generated params file has no comet_version line")

    values = {
        "database_name": database,
        "spectral_library_name": "",
        "num_threads": "1",
        "peptide_mass_tolerance_upper": "2.0",
        "peptide_mass_tolerance_lower": "-2.0",
        "peptide_mass_units": "0",
        "precursor_tolerance_type": "0",
        "allowed_missed_cleavage": "0",
        "num_enzyme_termini": "2",
        "digest_mass_range": "600.0 5000.0",
        "output_txtfile": "1",
        "output_pepxmlfile": "0",
        "output_sqtfile": "0",
        "output_mzidentmlfile": "0",
        "output_percolatorfile": "0",
        "variable_mod01": "0.0 X 0 3 -1 0 0 0.0",
        "fragindex_skipreadprecursors": "0",
    }
    if cysteine_mod is not None:
        values["add_C_cysteine"] = cysteine_mod
    for key, value in values.items():
        text = set_parameter(text, key, value)

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def peptide_spectrum_data(peptide):
    residue_masses = [RESIDUE_MASS[aa] for aa in peptide]
    peptide_mass = sum(residue_masses) + WATER
    precursor_mz = (peptide_mass + 2.0 * PROTON) / 2.0
    peaks = []
    for split in range(1, len(peptide)):
        b_mz = sum(residue_masses[:split]) + PROTON
        y_mz = sum(residue_masses[split:]) + WATER + PROTON
        peaks.extend((b_mz, y_mz))
    return precursor_mz, sorted(peaks)


def mgf_spectrum(peptide):
    precursor_mz, peaks = peptide_spectrum_data(peptide)

    lines = [
        "BEGIN IONS",
        "TITLE=scan=1001",
        "SCANS=1001",
        "RTINSECONDS=60",
        f"PEPMASS={precursor_mz:.6f}",
        "CHARGE=2+",
    ]
    lines.extend(f"{mass:.6f} 1000" for mass in peaks)
    lines.append("END IONS")
    return "\n".join(lines) + "\n"


def write_mzmlb(peptide, destination):
    try:
        import h5py
        import numpy as np
    except ImportError as error:
        raise RuntimeError("--mzmlb requires optional Python packages h5py and numpy") from error

    precursor_mz, ms2_mz = peptide_spectrum_data(peptide)
    ms1_mz = [100.0, 200.0]
    ms1_intensity = [100.0, 50.0]
    ms2_intensity = [1000.0] * len(ms2_mz)
    spectra = (
        ("scan=1000", 1, 30, 0, ms1_mz, ms1_intensity, None),
        ("scan=1001", 2, 60, len(ms1_mz), ms2_mz, ms2_intensity, precursor_mz),
    )

    def cv(parent, accession, name, value="", **extra):
        attributes = {
            "cvRef": "MS",
            "accession": accession,
            "name": name,
            "value": str(value),
        }
        attributes.update(extra)
        ET.SubElement(parent, "cvParam", attributes)

    root = ET.Element("mzML", xmlns="http://psi.hupo.org/ms/mzml", version="1.1.0")
    run = ET.SubElement(root, "run", id="cometplus-index-compatibility")
    spectrum_list = ET.SubElement(run, "spectrumList", count=str(len(spectra)))
    for index, (spectrum_id, level, retention, array_offset, mz_values, intensities, precursor_value) in enumerate(spectra):
        spectrum = ET.SubElement(
            spectrum_list, "spectrum", index=str(index), id=spectrum_id,
            defaultArrayLength=str(len(mz_values)),
        )
        cv(spectrum, "MS:1000511", "ms level", level)
        cv(spectrum, "MS:1000127", "centroid spectrum")
        scan_list = ET.SubElement(spectrum, "scanList", count="1")
        scan = ET.SubElement(scan_list, "scan")
        cv(
            scan, "MS:1000016", "scan start time", retention,
            unitCvRef="UO", unitAccession="UO:0000010", unitName="second",
        )
        if precursor_value is not None:
            precursor_list = ET.SubElement(spectrum, "precursorList", count="1")
            precursor = ET.SubElement(precursor_list, "precursor")
            selected_ions = ET.SubElement(precursor, "selectedIonList", count="1")
            selected_ion = ET.SubElement(selected_ions, "selectedIon")
            cv(selected_ion, "MS:1000744", "selected ion m/z", f"{precursor_value:.6f}")
            cv(selected_ion, "MS:1000041", "charge state", 2)
            activation = ET.SubElement(precursor, "activation")
            cv(activation, "MS:1000422", "beam-type collision-induced dissociation")

        arrays = ET.SubElement(spectrum, "binaryDataArrayList", count="2")
        for dataset, accession, name in (
            ("spectrum_mz", "MS:1000514", "m/z array"),
            ("spectrum_intensity", "MS:1000515", "intensity array"),
        ):
            array = ET.SubElement(arrays, "binaryDataArray", encodedLength="0")
            cv(array, "MS:1000523", "64-bit float")
            cv(array, accession, name)
            cv(array, "MS:1002841", "external HDF5 dataset", dataset)
            cv(array, "MS:1002842", "external offset", array_offset)
            cv(array, "MS:1002843", "external array length", len(mz_values))
            ET.SubElement(array, "binary")

    xml = ET.tostring(root, encoding="utf-8", xml_declaration=True)
    index_offsets = []
    cursor = 0
    for index in range(len(spectra)):
        cursor = xml.index(f'<spectrum index="{index}"'.encode("ascii"), cursor)
        index_offsets.append(cursor)
        cursor += 1
    index_offsets.append(xml.index(b"</spectrumList>", cursor))
    destination.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(destination, "w") as output:
        mzml = output.create_dataset(
            "mzML", data=np.frombuffer(xml, dtype="int8"), compression="gzip"
        )
        mzml.attrs["version"] = np.bytes_("mzMLb 1.0")
        output.create_dataset(
            "mzML_spectrumIndex", data=np.asarray(index_offsets, dtype="int64")
        )
        output.create_dataset(
            "mzML_spectrumIndex_idRef",
            data=np.frombuffer(
                ("\0".join(spectrum[0] for spectrum in spectra) + "\0").encode("ascii"),
                dtype="int8",
            ),
        )
        output.create_dataset(
            "spectrum_mz",
            data=np.asarray(ms1_mz + ms2_mz, dtype="float64"),
            compression="gzip",
        )
        output.create_dataset(
            "spectrum_intensity",
            data=np.asarray(ms1_intensity + ms2_intensity, dtype="float64"),
            compression="gzip",
        )


def snapshot(path):
    stat = path.stat()
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    return digest, stat.st_mtime_ns


def semantic_results(result_file):
    lines = result_file.read_text(encoding="utf-8", errors="replace").splitlines()
    header_index = next(
        (i for i, line in enumerate(lines) if line.startswith("scan\tnum\tcharge\t")),
        None,
    )
    if header_index is None:
        raise AssertionError(f"Comet txt result has no column header: {result_file}")
    columns = lines[header_index].split("\t")
    peptide_column = columns.index("plain_peptide")
    rows = [tuple(line.split("\t")) for line in lines[header_index + 1 :] if line.strip()]
    if not rows:
        raise AssertionError(f"Comet search produced no PSM rows: {result_file}")
    if not any(len(row) > peptide_column and row[peptide_column] == PEPTIDE for row in rows):
        raise AssertionError(f"Comet search did not identify {PEPTIDE}: {result_file}")
    return rows


def mutate_producer_version(source, destination, replacement):
    if len(replacement) != len(CURRENT_PRODUCER_VERSION):
        raise AssertionError("test producer versions must preserve header length")
    contents = source.read_bytes()
    marker = b"Comet version " + CURRENT_PRODUCER_VERSION
    offset = contents.find(marker)
    if offset < 0 or offset > contents.find(b"\n"):
        raise AssertionError(
            f"expected {CURRENT_PRODUCER_VERSION.decode()} provenance in {source.name}"
        )
    start = offset + len(b"Comet version ")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_bytes(contents[:start] + replacement + contents[start + len(replacement) :])
    return destination


class IndexCompatibilityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.binary = Path(cls.options.binary).resolve()
        if not cls.binary.is_file():
            raise RuntimeError(f"binary does not exist: {cls.binary}")

        cls.root = cls.options.work_dir
        cls.root.mkdir(parents=True, exist_ok=True)
        if any(cls.root.iterdir()):
            raise RuntimeError(f"work directory must be empty: {cls.root}")

        cls.fasta = cls.root / "tiny.fasta"
        cls.fasta.write_text(
            f">compatibility_fixture\n{PEPTIDE}ACDEFGHIK\n", encoding="ascii"
        )
        cls.mgf = cls.root / "tiny.mgf"
        cls.mgf.write_text(mgf_spectrum(PEPTIDE), encoding="ascii")
        cls.mzmlb = None
        if cls.options.mzmlb:
            cls.mzmlb = cls.root / "tiny.mzMLb"
            write_mzmlb(PEPTIDE, cls.mzmlb)

        generated_dir = cls.root / "params_template"
        generated_dir.mkdir()
        generated = run_command(cls.binary, ["-q"], generated_dir)
        if generated.returncode != 0:
            raise RuntimeError("could not generate params template:\n" + process_output(generated))
        cls.params_template = generated_dir / "comet.params.new"
        if not cls.params_template.is_file():
            raise RuntimeError("-q did not create comet.params.new")

        cls.build_params = make_params(
            cls.params_template, cls.root / "params" / "build.params", cls.fasta
        )
        cls.pi_fasta = cls.root / "tiny_pi.fasta"
        cls.fi_fasta = cls.root / "tiny_fi.fasta"
        shutil.copyfile(cls.fasta, cls.pi_fasta)
        shutil.copyfile(cls.fasta, cls.fi_fasta)
        cls.pi_index = cls.build_index(cls.pi_fasta, "-j", cls.build_params)
        cls.fi_index = cls.build_index(cls.fi_fasta, "-i", cls.build_params)

        for index in (cls.pi_index, cls.fi_index):
            header = index.read_bytes().splitlines()[0]
            if not header.startswith(b"Comet index database v5."):
                raise RuntimeError(f"index writer did not create unified v5: {index}")

        cls.old_params = make_params(
            cls.params_template,
            cls.root / "params" / "params_2026.01.params",
            cls.pi_index,
            version="2026.01",
        )

        cls.settings_fasta = cls.root / "tiny_settings.fasta"
        shutil.copyfile(cls.fasta, cls.settings_fasta)
        settings_params = make_params(
            cls.params_template,
            cls.root / "params" / "settings.params",
            cls.settings_fasta,
            cysteine_mod="58.021464",
        )
        cls.settings_index = cls.build_index(cls.settings_fasta, "-j", settings_params)

    @classmethod
    def tearDownClass(cls):
        print(f"\nFixture directory: {cls.root}")
        print(f"FASTA: {cls.fasta}")
        print(f"MGF: {cls.mgf} (precursor peptide {PEPTIDE})")
        if cls.mzmlb is not None:
            print(f"mzMLb: {cls.mzmlb}")
        print(f"PI index: {cls.pi_index}")
        print(f"FI index: {cls.fi_index}")
        if cls._temporary_directory is not None:
            cls._temporary_directory.cleanup()

    @classmethod
    def build_index(cls, fasta, flag, params):
        result = run_command(
            cls.binary,
            ["--params", params, "--database", fasta, flag],
            cls.root,
        )
        if result.returncode != 0:
            raise RuntimeError(
                f"index creation failed ({flag}) for {fasta}:\n{process_output(result)}"
            )
        index = Path(str(fasta) + ".idx")
        if not index.is_file():
            raise RuntimeError(f"index creation did not create {index}")
        return index

    def params_for(self, database, version=None, suffix="search"):
        return make_params(
            self.params_template,
            self.root / "params" / f"{suffix}_{len(list((self.root / 'params').glob(suffix + '_*.params')))}.params",
            database,
            version=version,
        )

    def invoke_search(self, databases, params, use_cli_databases, name, spectrum_path=None):
        run_dir = self.root / "runs" / name
        run_dir.mkdir(parents=True)
        spectrum_path = spectrum_path or self.mgf
        spectrum_input = run_dir / f"{name}{spectrum_path.suffix}"
        shutil.copyfile(spectrum_path, spectrum_input)
        before = {path: snapshot(path) for path in databases}
        args = ["--params", params, "--name", name, "--output-folder", run_dir]
        if use_cli_databases:
            for database in databases:
                args.extend(("--database", database))
        args.append(spectrum_input)
        result = run_command(self.binary, args, run_dir)
        output = process_output(result)
        for path in databases:
            self.assertEqual(snapshot(path), before[path], f"search modified reused index {path}")
        return result, output, run_dir

    def assert_search_succeeds(
        self, databases, params, use_cli_databases, name, spectrum_path=None
    ):
        result, output, run_dir = self.invoke_search(
            databases, params, use_cli_databases, name, spectrum_path
        )
        self.assertEqual(result.returncode, 0, output)
        result_files = sorted(run_dir.glob("*.txt"))
        self.assertEqual(len(result_files), 1, f"expected one txt result in {run_dir}: {output}")
        return semantic_results(result_files[0])

    def assert_failure(self, databases, params, use_cli_databases, name, tokens):
        result, output, _ = self.invoke_search(
            databases, params, use_cli_databases, name
        )
        self.assertNotEqual(result.returncode, 0, output)
        lowered = output.lower()
        for token in tokens:
            self.assertIn(token.lower(), lowered, output)
        return output

    def test_release_metadata_does_not_change_search_results(self):
        for kind, source in (("pi", self.pi_index), ("fi", self.fi_index)):
            with self.subTest(index_type=kind):
                baseline_params = self.params_for(source, suffix=f"{kind}_baseline")
                baseline = self.assert_search_succeeds(
                    [source], baseline_params, False, f"{kind}_baseline"
                )
                for version in COMPATIBLE_VERSIONS:
                    mutated = mutate_producer_version(
                        source,
                        self.root / "mutated" / f"{kind}_{version.decode()}.idx",
                        version,
                    )
                    params = self.params_for(mutated, suffix=f"{kind}_{version.decode()}")
                    current_result = self.assert_search_succeeds(
                        [mutated], params, True, f"{kind}_{version.decode()}"
                    )
                    self.assertEqual(current_result, baseline)

    def test_2026_01_params_and_mixed_version_multi_index(self):
        current_result = self.assert_search_succeeds(
            [self.pi_index], self.params_for(self.pi_index, suffix="params_current"), False,
            "params_current",
        )
        old_params_result = self.assert_search_succeeds(
            [self.pi_index], self.old_params, False, "params_2026_01"
        )
        self.assertEqual(old_params_result, current_result)

        for kind, source in (("pi", self.pi_index), ("fi", self.fi_index)):
            old_index = mutate_producer_version(
                source,
                self.root / "mutated" / f"multi_{kind}_2026.01.idx",
                b"2026.01",
            )
            future_index = mutate_producer_version(
                source,
                self.root / "mutated" / f"multi_{kind}_2099.99.idx",
                b"2099.99",
            )
            multi_params = self.params_for(source, suffix=f"multi_{kind}_versions")
            multi_result = self.assert_search_succeeds(
                [old_index, future_index], multi_params, True, f"multi_{kind}_mixed_versions"
            )
            baseline_params = self.params_for(source, suffix=f"multi_{kind}_baseline")
            baseline = self.assert_search_succeeds(
                [source], baseline_params, False, f"multi_{kind}_baseline"
            )
            self.assertEqual(multi_result, baseline)

    def test_mixed_index_types_and_incompatible_index_settings_are_rejected(self):
        params = self.params_for(self.pi_index, suffix="rejections")
        self.assert_failure(
            [self.pi_index, self.fi_index], params, True, "mixed_index_types",
            ["mixed .idx types"],
        )
        self.assert_failure(
            [self.pi_index, self.settings_index], params, True, "mixed_index_settings",
            ["incompatible index header field", "staticmod"],
        )

    def test_mzmlb_matches_mgf_for_peptide_and_fragment_indexes(self):
        if not self.options.mzmlb:
            self.skipTest("pass --mzmlb to include the optional HDF5-backed fixture")
        for kind, source in (("pi", self.pi_index), ("fi", self.fi_index)):
            with self.subTest(index_type=kind):
                params = self.params_for(source, suffix=f"{kind}_mzmlb_parity")
                mgf_rows = self.assert_search_succeeds(
                    [source], params, False, f"{kind}_mzmlb_mgf", self.mgf
                )
                mzmlb_rows = self.assert_search_succeeds(
                    [source], params, False, f"{kind}_mzmlb", self.mzmlb
                )
                self.assertEqual(mzmlb_rows, mgf_rows)

    def test_header_diagnostics_for_legacy_unsupported_and_malformed_files(self):
        cases = (
            (
                "legacy_pi",
                b"Comet peptide index database.  Comet version 2026.01\n",
                ("unsupported index format", "legacy peptide index", "-j"),
            ),
            (
                "legacy_fi",
                b"Comet fragment ion index plain peptides.  Comet version 2026.01\n",
                ("unsupported index format", "legacy fragment ion index", "-i"),
            ),
            (
                "v4",
                b"Comet index database v4.  Comet version 2026.01\n",
                ("unsupported index format", "supported format: unified v5"),
            ),
            (
                "v50",
                b"Comet index database v50.  Comet version 2026.03\n",
                ("unsupported index format", "unified v50"),
            ),
            (
                "unknown_version",
                b"Comet index database v6.  Comet version 2026.03\n",
                ("unsupported index format", "supported format: unified v5"),
            ),
            (
                "v5x",
                b"Comet index database v5x.  Comet version 2026.03\n",
                ("invalid index header", "supported format: unified v5"),
            ),
            (
                "missing_period",
                b"Comet index database v5  Comet version 2026.03\n",
                ("invalid index header", "supported format: unified v5"),
            ),
            (
                "malformed",
                b"not a Comet index\n",
                ("invalid index header", "supported format: unified v5"),
            ),
            (
                "empty",
                b"",
                ("invalid index header", "empty file", "supported format: unified v5"),
            ),
        )

        for label, header, tokens in cases:
            with self.subTest(header=label):
                bad_index = self.root / "invalid_headers" / f"{label}.idx"
                bad_index.parent.mkdir(parents=True, exist_ok=True)
                bad_index.write_bytes(header)
                params = self.params_for(
                    bad_index, suffix=f"header_{label}_single"
                )
                output = self.assert_failure(
                    [bad_index], params, False, f"header_{label}_single", tokens
                )
                self.assertIn(str(bad_index), output)
                self.assertRegex(output.lower(), r"rebuild from the fasta with -i|rebuild from the fasta with -j")

        # Exercise the CometPlus multi-database header probe as well as the core reader.
        for label, header, tokens in (
            ("legacy_pi", cases[0][1], cases[0][2]),
            ("legacy_fi", cases[1][1], cases[1][2]),
            ("v50", cases[3][1], cases[3][2]),
            ("v5x", cases[5][1], cases[5][2]),
        ):
            with self.subTest(multi_probe=label):
                bad_index = self.root / "multi_invalid_headers" / f"{label}.idx"
                bad_index.parent.mkdir(parents=True, exist_ok=True)
                bad_index.write_bytes(header)
                params = self.params_for(self.pi_index, suffix=f"header_{label}_multi")
                output = self.assert_failure(
                    [bad_index, self.pi_index], params, True, f"header_{label}_multi", tokens
                )
                self.assertIn(str(bad_index), output)

    def test_truncated_index_and_int64_max_footer_offset_are_rejected(self):
        for kind, source in (("pi", self.pi_index), ("fi", self.fi_index)):
            with self.subTest(index_type=kind):
                original = source.read_bytes()
                truncated = self.root / "corrupt" / f"{kind}_truncated.idx"
                truncated.parent.mkdir(parents=True, exist_ok=True)
                truncated.write_bytes(original[:-1])
                params = self.params_for(truncated, suffix=f"{kind}_truncated")
                self.assert_failure(
                    [truncated], params, False, f"{kind}_truncated",
                    ["truncated or corrupt unified v5 footer"],
                )

                offset_width = struct.calcsize("@q")
                for offset_name, start in (
                    ("first_footer_offset", len(original) - 2 * offset_width),
                    ("last_footer_offset", len(original) - offset_width),
                ):
                    bad_offset = self.root / "corrupt" / f"{kind}_{offset_name}.idx"
                    bad_offset.write_bytes(
                        original[:start]
                        + struct.pack("@q", (1 << 63) - 1)
                        + original[start + offset_width :]
                    )
                    params = self.params_for(bad_offset, suffix=f"{kind}_{offset_name}")
                    self.assert_failure(
                        [bad_offset], params, False, f"{kind}_{offset_name}",
                        ["truncated or corrupt unified v5 footer"],
                    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, help="path to the rebuilt cometplus binary")
    parser.add_argument(
        "--work-dir",
        help="empty directory for persistent fixtures (default: temporary directory)",
    )
    parser.add_argument(
        "--mzmlb",
        action="store_true",
        help="also generate an HDF5 mzMLb fixture and compare PI/FI search rows",
    )
    args = parser.parse_args()

    if args.work_dir:
        work_dir = Path(args.work_dir).resolve()
        work_dir.mkdir(parents=True, exist_ok=True)
        temporary_directory = None
    else:
        temporary_directory = tempfile.TemporaryDirectory(prefix="cometplus-index-compat-")
        work_dir = Path(temporary_directory.name)

    IndexCompatibilityTests.options = argparse.Namespace(
        binary=args.binary,
        work_dir=work_dir,
        mzmlb=args.mzmlb,
    )
    IndexCompatibilityTests._temporary_directory = temporary_directory
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(IndexCompatibilityTests)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    raise SystemExit(0 if result.wasSuccessful() else 1)


if __name__ == "__main__":
    main()

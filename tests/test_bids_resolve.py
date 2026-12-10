#!/usr/bin/env python3
"""Unit tests for src/lib/nm_bids.py, the BIDS input rules.

Each test builds a small synthetic BIDS tree in a temporary directory. The
images are empty placeholder files: the resolver only reads filenames,
sidecars and bval files, never image data. Run through
tests/smoke_test_bids_resolve.sh, or directly:

  python3 -I tests/test_bids_resolve.py
"""

import json
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src", "lib"))
import nm_bids as pb  # noqa: E402


class BidsTree:
    def __init__(self, root):
        self.root = root
        self.write("dataset_description.json", {"Name": "t", "BIDSVersion": "1.10.0"})

    def write(self, rel, content=""):
        path = os.path.join(self.root, rel)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as f:
            f.write(json.dumps(content) if isinstance(content, dict) else content)
        return path

    def dwi(self, ses_rel, stem, n_vols, meta=None):
        """One DWI series: image, bval/bvec with n_vols entries, sidecar."""
        base = f"{ses_rel}/dwi/{stem}"
        img = self.write(base + ".nii.gz")
        self.write(base + ".bval", " ".join(["0"] + ["1000"] * (n_vols - 1)) + "\n")
        self.write(base + ".bvec", "0\n0\n0\n")
        if meta is not None:
            self.write(base + ".json", meta)
        return img

    def epi(self, ses_rel, stem, pe, intended_for):
        """One b0-only fmap/ EPI fieldmap: image and sidecar, no bval/bvec."""
        base = f"{ses_rel}/fmap/{stem}"
        img = self.write(base + ".nii.gz")
        meta = {"PhaseEncodingDirection": pe, "TotalReadoutTime": 0.03}
        if intended_for is not None:
            meta["IntendedFor"] = intended_for
        self.write(base + ".json", meta)
        return img


S = "sub-01/ses-a"
P = "sub-01_ses-a"


class ResolverTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.t = BidsTree(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def test_opposite_pair_is_topup_main_has_more_volumes(self):
        rev = self.t.dwi(S, f"{P}_dir-AP_dwi", 7, {"PhaseEncodingDirection": "j-"})
        main = self.t.dwi(S, f"{P}_dir-PA_dwi", 100, {"PhaseEncodingDirection": "j",
                                                       "TotalReadoutTime": 0.06})
        sel = pb.select_dwi(self.t.root, "01", "a")
        self.assertEqual((sel["dwi"], sel["dwi_rev"], sel["route"]), (main, rev, "topup"))
        meta = pb.sidecar(self.t.root, main)
        self.assertEqual((meta["pe"], meta["readout"]), ("j", "0.06"))
        self.assertTrue(meta["bval"].endswith("_dir-PA_dwi.bval"))

    def test_single_series_is_synb0(self):
        main = self.t.dwi(S, f"{P}_dwi", 50, {"PhaseEncodingDirection": "j"})
        sel = pb.select_dwi(self.t.root, "sub-01", "ses-a")
        self.assertEqual((sel["dwi"], sel["dwi_rev"], sel["route"]), (main, "", "synb0"))

    def test_fmap_epi_intended_for_the_series_is_the_reverse(self):
        main = self.t.dwi(S, f"{P}_dwi", 50, {"PhaseEncodingDirection": "j-"})
        intended = [f"ses-a/dwi/{P}_dwi.nii.gz"]
        self.t.epi(S, f"{P}_acq-dwi_dir-AP_epi", "j-", intended)   # same direction: skipped
        rev = self.t.epi(S, f"{P}_acq-dwi_dir-PA_epi", "j", intended)
        sel = pb.select_dwi(self.t.root, "01", "a")
        self.assertEqual((sel["dwi"], sel["dwi_rev"], sel["route"]), (main, rev, "topup"))
        self.assertTrue(any("fmap/" in n for n in sel["notes"]))
        meta = pb.sidecar(self.t.root, rev)
        self.assertEqual((meta["pe"], meta["bval"], meta["bvec"]), ("j", "", ""))

    def test_fmap_epi_bids_uri_form(self):
        self.t.dwi(S, f"{P}_dwi", 50, {"PhaseEncodingDirection": "j-"})
        rev = self.t.epi(S, f"{P}_dir-PA_epi", "j", f"bids::{S}/dwi/{P}_dwi.nii.gz")
        self.assertEqual(pb.select_dwi(self.t.root, "01", "a")["dwi_rev"], rev)

    def test_fmap_epi_without_intended_for_is_ignored(self):
        self.t.dwi(S, f"{P}_dwi", 50, {"PhaseEncodingDirection": "j-"})
        self.t.epi(S, f"{P}_dir-PA_epi", "j", None)
        self.t.epi(S, f"{P}_acq-bold_dir-PA_epi", "j", [f"ses-a/func/{P}_task-x_bold.nii.gz"])
        sel = pb.select_dwi(self.t.root, "01", "a")
        self.assertEqual((sel["dwi_rev"], sel["route"]), ("", "synb0"))

    def test_two_opposite_fmap_epis_is_an_error(self):
        self.t.dwi(S, f"{P}_dwi", 50, {"PhaseEncodingDirection": "j-"})
        intended = [f"ses-a/dwi/{P}_dwi.nii.gz"]
        self.t.epi(S, f"{P}_run-1_dir-PA_epi", "j", intended)
        self.t.epi(S, f"{P}_run-2_dir-PA_epi", "j", intended)
        with self.assertRaisesRegex(pb.BidsError, "2 fmap/ EPI fieldmaps"):
            pb.select_dwi(self.t.root, "01", "a")

    def test_dwi_pair_wins_over_fmap_epi(self):
        rev = self.t.dwi(S, f"{P}_dir-AP_dwi", 7, {"PhaseEncodingDirection": "j-"})
        main = self.t.dwi(S, f"{P}_dir-PA_dwi", 100, {"PhaseEncodingDirection": "j"})
        self.t.epi(S, f"{P}_dir-AP_epi", "j-", [f"ses-a/dwi/{P}_dir-PA_dwi.nii.gz"])
        sel = pb.select_dwi(self.t.root, "01", "a")
        self.assertEqual((sel["dwi"], sel["dwi_rev"], sel["route"]), (main, rev, "topup"))
        self.assertTrue(any("ignored" in n for n in sel["notes"]))

    def test_missing_phase_encoding_direction(self):
        main = self.t.dwi(S, f"{P}_dwi", 50, {"PhaseEncodingAxis": "j"})
        meta = pb.sidecar(self.t.root, main)
        self.assertEqual(meta["pe"], "")
        self.assertIn("no polarity", pb.describe_pe(meta))

    def test_pair_without_direction_cannot_be_paired(self):
        self.t.dwi(S, f"{P}_dir-PA_dwi", 100, {"PhaseEncodingDirection": "j"})
        self.t.dwi(S, f"{P}_dir-AP_dwi", 7, {"PhaseEncodingAxis": "j"})
        with self.assertRaisesRegex(pb.BidsError, "cannot pair"):
            pb.select_dwi(self.t.root, "01", "a")

    def test_same_direction_pair_is_an_error(self):
        self.t.dwi(S, f"{P}_run-1_dwi", 100, {"PhaseEncodingDirection": "j"})
        self.t.dwi(S, f"{P}_run-2_dwi", 7, {"PhaseEncodingDirection": "j"})
        with self.assertRaisesRegex(pb.BidsError, "not opposite"):
            pb.select_dwi(self.t.root, "01", "a")

    def test_equal_volume_pair_is_an_error(self):
        self.t.dwi(S, f"{P}_dir-PA_dwi", 50, {"PhaseEncodingDirection": "j"})
        self.t.dwi(S, f"{P}_dir-AP_dwi", 50, {"PhaseEncodingDirection": "j-"})
        with self.assertRaisesRegex(pb.BidsError, "ambiguous"):
            pb.select_dwi(self.t.root, "01", "a")

    def test_three_series_is_an_error(self):
        for i in (1, 2, 3):
            self.t.dwi(S, f"{P}_run-{i}_dwi", 10 * i, {"PhaseEncodingDirection": "j"})
        with self.assertRaisesRegex(pb.BidsError, "3 DWI series"):
            pb.select_dwi(self.t.root, "01", "a")

    def test_top_level_sidecar_is_inherited_and_overridden(self):
        self.t.write("dwi.json", {"PhaseEncodingDirection": "j-", "TotalReadoutTime": 0.05})
        main = self.t.dwi(S, f"{P}_dwi", 50, {"TotalReadoutTime": 0.07})
        meta = pb.sidecar(self.t.root, main)
        self.assertEqual((meta["pe"], meta["readout"]), ("j-", "0.07"))

    def test_inheritance_respects_entities(self):
        self.t.write("acq-other_dwi.json", {"PhaseEncodingDirection": "i"})
        main = self.t.dwi(S, f"{P}_acq-mine_dwi", 50, {})
        self.assertEqual(pb.sidecar(self.t.root, main)["pe"], "")

    def test_missing_total_readout_time_is_empty(self):
        main = self.t.dwi(S, f"{P}_dwi", 50, {"PhaseEncodingDirection": "j"})
        self.assertEqual(pb.sidecar(self.t.root, main)["readout"], "")

    def test_anat_two_t1w_is_reported(self):
        self.t.write(f"{S}/anat/{P}_run-1_T1w.nii.gz")
        self.t.write(f"{S}/anat/{P}_run-2_T1w.nii.gz")
        self.t.write(f"{S}/anat/{P}_FLAIR.nii.gz")
        anat, errors = pb.select_anat(self.t.root, "01", "a")
        self.assertEqual(anat, {"t1": ""})
        self.assertIn("2 T1w images", errors["t1"])

    def test_two_sidecars_at_one_level_exact_match_applies(self):
        self.t.dwi(S, f"{P}_dwi", 50, {"PhaseEncodingDirection": "j-"})
        self.t.epi(S, f"{P}_dir-PA_epi", "j", None)
        other = self.t.epi(S, f"{P}_acq-b0_dir-PA_epi", "j", [f"ses-a/dwi/{P}_dwi.nii.gz"])
        self.assertEqual(pb.sidecar(self.t.root, other)["pe"], "j")
        self.assertEqual(pb.select_dwi(self.t.root, "01", "a")["dwi_rev"], other)

    def test_labels(self):
        self.assertEqual(pb.label("sub-123S4567", "sub"), "123S4567")
        self.assertEqual(pb.label("123S4567", "sub"), "123S4567")
        with self.assertRaises(pb.BidsError):
            pb.label("123_S_4567", "sub")

    def test_subject_without_sessions_is_session_1(self):
        main = self.t.dwi("sub-02", "sub-02_dwi", 50, {"PhaseEncodingDirection": "j-"})
        rev = self.t.epi("sub-02", "sub-02_dir-PA_epi", "j", ["dwi/sub-02_dwi.nii.gz"])
        t1 = self.t.write("sub-02/anat/sub-02_T1w.nii.gz")
        sel = pb.select_dwi(self.t.root, "02", "ses-1")
        self.assertEqual((sel["dwi"], sel["dwi_rev"], sel["route"]), (main, rev, "topup"))
        self.assertEqual(pb.select_anat(self.t.root, "02", "1")[0]["t1"], t1)
        with self.assertRaisesRegex(pb.BidsError, "pass --timepoint 1"):
            pb.select_dwi(self.t.root, "02", "a")
        rows = pb.list_rows(self.t.root)
        self.assertEqual([(r["sub"], r["ses"], r["route"], r["issue"]) for r in rows],
                         [("sub-02", "ses-1", "topup", "")])

    def test_session_folder_still_required_when_sessions_exist(self):
        self.t.dwi(S, f"{P}_dwi", 50, {"PhaseEncodingDirection": "j"})
        with self.assertRaisesRegex(pb.BidsError, "no session folder"):
            pb.select_dwi(self.t.root, "01", "1")

    def test_list_reports_issues_per_session(self):
        self.t.dwi(S, f"{P}_dwi", 50, {"PhaseEncodingDirection": "j"})
        self.t.write(f"{S}/anat/{P}_T1w.nii.gz")
        self.t.dwi("sub-01/ses-b", "sub-01_ses-b_dwi", 50, {})
        rows = {r["ses"]: r for r in pb.list_rows(self.t.root)}
        self.assertEqual((rows["ses-a"]["route"], rows["ses-a"]["issue"]), ("synb0", ""))
        self.assertIn("no PhaseEncodingDirection", rows["ses-b"]["issue"])


if __name__ == "__main__":
    unittest.main(verbosity=2)

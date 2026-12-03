"""Tests for the TLS segment-table converter (topology_tls)."""
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
from simsoma import topology_io, topology_tls  # noqa: E402

# trunk: 1 -> 2 -> 3 (order 0, 2 m each, base 0/2/4); branch 4 (order 1) on segment 2 at base 3.0,
# continued by 5; branch 6 (order 1) on segment 3 at base 5.0; 7 (order 2) on 5.
HEADER = "segment\tparent_segment\tbranch_order\tlength_m\tbase_distance_m\tdiameter_base_cm\n"
ROWS = [(1, 0, 0, 2.0, 0.0, 30), (2, 1, 0, 2.0, 2.0, 25), (3, 2, 0, 2.0, 4.0, 20),
        (4, 2, 1, 1.0, 3.0, 8), (5, 4, 1, 1.0, 4.0, 6), (6, 3, 1, 0.5, 5.0, 5), (7, 5, 2, 0.4, 4.5, 2)]


def write(rows, extra=""):
    d = Path(tempfile.mkdtemp())
    p = d / "seg.txt"
    p.write_text(HEADER + "".join("\t".join(map(str, r)) + "\n" for r in rows) + extra)
    return p


class TLSTests(unittest.TestCase):
    def test_axes_positions_and_load(self):
        rows = topology_tls.read_segment_table(write(ROWS))
        topo, rep = topology_tls.convert(rows, prune=False)
        self.assertEqual(rep["n_axes_total"], 4)
        br = {b["source_start_segment"]: b for b in topo["branches"]}
        self.assertAlmostEqual(br[1]["length"], 6.0); self.assertAlmostEqual(br[4]["length"], 2.0)
        ev = {e["target"]: e for e in topo["events"] if e["type"] == "branch"}
        self.assertAlmostEqual(ev[br[4]["id"]]["pos"], 3.0 / 6.0)     # base 3 on a 6 m trunk
        self.assertAlmostEqual(ev[br[6]["id"]]["pos"], 5.0 / 6.0)
        self.assertAlmostEqual(ev[br[7]["id"]]["pos"], (4.5 - 3.0) / 2.0)
        self.assertEqual(rep["n_organs"], 4)
        self.assertAlmostEqual(br[7]["start_age"], 3.0 + 1.5)              # path coordinate
        self.assertAlmostEqual(br[7]["end_age"] - br[7]["start_age"], br[7]["length"])
        p = Path(tempfile.mkdtemp()) / "t.json"; p.write_text(json.dumps(topo))
        t = topology_io.load_topology_auto(p, mapping={"unit": "meters", "rate": 10.0, "mode": "deterministic"})
        self.assertEqual(len(t["branches"]), 4)

    def test_pruning_keeps_ancestors_only(self):
        rows = topology_tls.read_segment_table(write(ROWS))
        topo, rep = topology_tls.convert(rows, organs=[7])           # tip of the order-2 axis
        self.assertEqual(rep["n_branches"], 3)                         # trunk, axis 4-5, axis 7
        self.assertEqual(rep["n_organs"], 1)
        self.assertEqual({b["source_start_segment"] for b in topo["branches"]}, {1, 4, 7})

    def test_organ_policies(self):
        rows = topology_tls.read_segment_table(write(ROWS))
        self.assertEqual(topology_tls.convert(rows, organs="min_order:1")[1]["n_organs"], 3)
        self.assertEqual(topology_tls.convert(rows, organs="orders:2")[1]["n_organs"], 1)
        a = topology_tls.convert(rows, organs="random:2", seed=3)[0]
        b = topology_tls.convert(rows, organs="random:2", seed=3)[0]
        self.assertEqual(a, b)
        self.assertEqual(topology_tls.convert(rows, min_axis_length=1.0)[1]["n_organs"], 2)
        with self.assertRaises(ValueError):
            topology_tls.convert(rows, organs=[2])                     # not an axis tip

    def test_several_same_order_children(self):
        rows = topology_tls.read_segment_table(write(ROWS + [(8, 2, 0, 0.3, 4.0, 4)]))
        topo, rep = topology_tls.convert(rows, prune=False)
        self.assertEqual(rep["n_axes_total"], 5)
        self.assertTrue(any("same-order" in w for w in rep["warnings"]))
        trunk = [b for b in topo["branches"] if b["parent"] is None][0]
        self.assertEqual(trunk["source_tip_segment"], 3)                # thicker child continues the trunk

    def test_errors(self):
        with self.assertRaises(ValueError):                             # missing parent
            topology_tls.convert(topology_tls.read_segment_table(write([(1, 0, 0, 1.0, 0.0, 1), (2, 9, 0, 1.0, 1.0, 1)])))
        with self.assertRaises(ValueError):
            topology_tls.convert(topology_tls.read_segment_table(write([(1, 0, 0, 1.0, 0.0, 1), (2, 0, 0, 1.0, 0.0, 1)])))  # two roots
        p = Path(tempfile.mkdtemp()) / "bad.txt"; p.write_text("segment\tlength_m\n1\t2\n")
        with self.assertRaises(ValueError):
            topology_tls.read_segment_table(p)




# rTwig-style table: a new segment starts at every fork, so a child starts at the distal end of its
# parent segment. Chain distances: 1:0, 2:2, 3:4, 8:6 (trunk 1-2-3-8, 7 m); 4:4, 5:5, 9:6 (axis 4-5-9,
# 2.5 m); 6:6 (axis 6); 7:6 (axis 7, on segment 5). base_distance_m = chain + OFFSET except the root.
OFFSET = -0.7
CHAIN = {1: 0.0, 2: 2.0, 3: 4.0, 8: 6.0, 4: 4.0, 5: 5.0, 9: 6.0, 6: 6.0, 7: 6.0}
RTWIG = [(1, 0, 0, 2.0, 30), (2, 1, 0, 2.0, 25), (3, 2, 0, 2.0, 20), (8, 3, 0, 1.0, 15), (4, 2, 1, 1.0, 8),
         (5, 4, 1, 1.0, 6), (9, 5, 1, 0.5, 5), (6, 3, 1, 0.5, 5), (7, 5, 2, 0.4, 2)]


def rtwig_rows(offset):
    return [(s, p, o, length, (CHAIN[s] + offset) if p else 0.0, dia) for s, p, o, length, dia in RTWIG]


class TLSFrameTests(unittest.TestCase):
    """position frames (simSOMA 0.3.1): base_distance (default) and topology; frame-offset report."""

    def _convert(self, offset, position):
        rows = topology_tls.read_segment_table(write(rtwig_rows(offset)))
        topo, rep = topology_tls.convert(rows, prune=False, position=position)
        br = {b["source_start_segment"]: b for b in topo["branches"]}
        ev = {e["target"]: e["pos"] for e in topo["events"] if e["type"] == "branch"}
        return topo, rep, br, ev

    def test_offset_report_and_warning(self):
        _, rep, _, _ = self._convert(OFFSET, "base_distance")
        off = rep["frame_offset"]
        self.assertEqual(off["n_segments"], 8)
        self.assertAlmostEqual(off["median_m"], OFFSET); self.assertAlmostEqual(off["intercept_m"], OFFSET)
        self.assertAlmostEqual(off["sd_m"], 0.0); self.assertAlmostEqual(off["slope_per_segment_m"], 0.0)
        self.assertEqual(rep["position_frame"], "base_distance")
        self.assertTrue(any("base_distance_m differs" in w for w in rep["warnings"]))
        _, rep_t, _, _ = self._convert(OFFSET, "topology")
        self.assertFalse(any("base_distance_m differs" in w for w in rep_t["warnings"]))
        self.assertEqual(rep_t["frame_offset"], off)                      # reported in both frames
        _, rep0, _, _ = self._convert(0.0, "base_distance")
        self.assertEqual(rep0["warnings"], [])

    def test_topology_frame_paths_equal_chain(self):
        topo, rep, br, ev = self._convert(OFFSET, "topology")
        self.assertAlmostEqual(ev[br[4]["id"]], 4.0 / 7.0)                # distal end of segment 2
        self.assertAlmostEqual(ev[br[6]["id"]], 6.0 / 7.0)
        self.assertAlmostEqual(ev[br[7]["id"]], (6.0 - 4.0) / 2.5)
        for b in topo["branches"]:                                        # root-to-tip = summed lengths
            tip = b["source_tip_segment"]
            self.assertAlmostEqual(b["end_age"], CHAIN[tip] + dict((s, l) for s, _, _, l, _ in RTWIG)[tip])
        self.assertAlmostEqual(rep["max_tip_distance_m"], 7.0)                # trunk tip: 6 + 1 m

    def test_base_distance_frame_unchanged_and_offset_shifts_first_axis(self):
        topo, rep, br, ev = self._convert(OFFSET, "base_distance")
        self.assertAlmostEqual(ev[br[4]["id"]], (4.0 + OFFSET) / 7.0)    # laterals of the trunk shift by the offset
        self.assertAlmostEqual(ev[br[7]["id"]], (6.0 - 4.0) / 2.5)        # within other axes the offset cancels
        self.assertAlmostEqual(br[7]["end_age"], 6.4 + OFFSET)
        # same as 0.3.0 on the fixture with children part-way along segments
        rows = topology_tls.read_segment_table(write(ROWS))
        b = topology_tls.convert(rows, prune=False)
        d = topology_tls.convert(rows, prune=False, position="base_distance")
        self.assertEqual(b, d)

    def test_frames_agree_without_offset(self):
        t_b, _, _, _ = self._convert(0.0, "base_distance")
        t_t, _, _, _ = self._convert(0.0, "topology")
        self.assertEqual(t_b["branches"], t_t["branches"]); self.assertEqual(t_b["events"], t_t["events"])

    def test_invalid_frame_and_cli(self):
        rows = topology_tls.read_segment_table(write(ROWS))
        with self.assertRaises(ValueError):
            topology_tls.convert(rows, position="chain")
        seg = write(rtwig_rows(OFFSET)); out = seg.parent / "t.json"; rep = seg.parent / "r.json"
        self.assertEqual(topology_tls.main([str(seg), str(out), "--position", "topology", "--report", str(rep)]), 0)
        r = json.loads(rep.read_text())
        self.assertEqual(r["position_frame"], "topology"); self.assertAlmostEqual(r["frame_offset"]["median_m"], OFFSET)


class TLSConfigInputTests(unittest.TestCase):
    """topology.topology_tls: TLS segment table as a config input mode."""

    def _cfg(self, topology, d):
        from simsoma import run_from_config as rfc
        raw = {"run": {"experiment_name": "e", "outdir_root": str(d / "out"), "seed": 1},
               "topology": topology, "simulation": {"n_sim": 1}}
        cfgp = d / "c.json"; cfgp.write_text(json.dumps(raw))
        return rfc, rfc._normalize_config(raw), cfgp

    def test_materialized_topology_matches_converter(self):
        seg = write(ROWS); d = seg.parent
        rfc, cfg, cfgp = self._cfg({"topology_tls": {"segments": str(seg), "organs": "min_order:1"},
                                    "mapping_rate": 5.0}, d)
        self.assertEqual(cfg["mapping_unit"], "meters")                 # default for TLS input
        rfc._materialize_tls_topology(cfg, config_path=cfgp)
        got = json.loads(Path(cfg["topology_json"]).read_text())
        ref = topology_tls.convert(topology_tls.read_segment_table(seg), organs="min_order:1",
                                   source_name=seg.name)[0]
        self.assertEqual(got, ref)
        rep = json.loads((Path(cfg["topology_json"]).parent / "tls_conversion_report.json").read_text())
        self.assertEqual(len(rep["source_sha256"]), 64)
        t = topology_io.load_topology_auto(Path(cfg["topology_json"]),
                                           mapping={"unit": "meters", "rate": 5.0, "mode": "deterministic"})
        self.assertEqual(len(t["branches"]), 4)                          # trunk kept as ancestor

    def test_string_shorthand_and_errors(self):
        seg = write(ROWS); d = seg.parent
        rfc, cfg, cfgp = self._cfg({"topology_tls": str(seg), "mapping_rate": 5.0}, d)
        rfc._materialize_tls_topology(cfg, config_path=cfgp)
        self.assertTrue(Path(cfg["topology_json"]).exists())
        bad = [({"topology_tls": str(seg), "topology_json": "x.json", "mapping_rate": 5.0}, "not both"),
               ({"topology_tls": {"segments": str(seg), "organ": "all"}, "mapping_rate": 5.0}, "unknown keys"),
               ({"topology_tls": {"organs": "all"}, "mapping_rate": 5.0}, "segments"),
               ({"topology_tls": str(seg), "mapping_unit": "years", "mapping_rate": 5.0}, "meters")]
        for topo, msg in bad:
            rfc, cfg, cfgp = self._cfg(topo, d)
            with self.assertRaisesRegex(ValueError, msg):
                rfc._materialize_tls_topology(cfg, config_path=cfgp)
        rfc, cfg, cfgp = self._cfg({"topology_tls": str(d / "missing.txt"), "mapping_rate": 5.0}, d)
        with self.assertRaises(FileNotFoundError):
            rfc._materialize_tls_topology(cfg, config_path=cfgp)

    def test_position_key(self):
        seg = write(rtwig_rows(OFFSET)); d = seg.parent
        rfc, cfg, cfgp = self._cfg({"topology_tls": {"segments": str(seg), "position": "topology"},
                                    "mapping_rate": 5.0}, d)
        rfc._materialize_tls_topology(cfg, config_path=cfgp)
        got = json.loads(Path(cfg["topology_json"]).read_text())
        ref = topology_tls.convert(topology_tls.read_segment_table(seg), source_name=seg.name, position="topology")[0]
        self.assertEqual(got, ref)
        rfc, cfg, cfgp = self._cfg({"topology_tls": {"segments": str(seg), "position": "chain"},
                                    "mapping_rate": 5.0}, d)
        with self.assertRaisesRegex(ValueError, "position"):
            rfc._materialize_tls_topology(cfg, config_path=cfgp)

    def test_example_config_and_table(self):
        cfg = json.loads((ROOT / "simSOMA_configs" / "example_tls_tree.json").read_text())
        seg = ROOT / cfg["topology"]["topology_tls"]["segments"]
        topo, rep = topology_tls.convert(topology_tls.read_segment_table(seg))
        self.assertEqual(rep["n_organs"], 17)
        self.assertEqual(rep["warnings"], [])


if __name__ == "__main__":
    unittest.main()

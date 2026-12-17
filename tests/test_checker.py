import io
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import yaml

from scripts import check_finding as checker


class CheckerTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.findings = self.root / "findings"
        self.findings.mkdir()
        self.enterContext(patch.multiple(checker, REPO_ROOT=self.root, FINDINGS_DIR=self.findings))

    def write(self, slug, **fields):
        path = self.findings / (slug + ".md")
        meta = dict(id=slug, kind="test", discoverer="@demo", claim="Test", short_description="Test")
        meta.update(fields)
        path.write_text("---\n" + yaml.safe_dump(meta) + "---\n")
        return path

    def check(self, *paths):
        output = io.StringIO()
        with patch.object(sys, "argv", ["check", "--offline", *map(str, paths)]), redirect_stdout(output):
            result = checker.main()
        return result, output.getvalue()

    def test_parse_once_per_run_and_keep_matches(self):
        self.write("one", identifiers=["TIC 123456"], coords=dict(ra_deg=359.9, dec_deg=0))
        self.write("two", identifiers={"tic": 123456}, moving=True, coords=dict(ra_deg=0.1, dec_deg=0))
        with patch.object(checker, "parse_frontmatter", wraps=checker.parse_frontmatter) as parse:
            result, out = self.check()
            self.assertEqual(parse.call_count, 2)
        self.assertEqual(result, 0)
        self.assertEqual(out.count("sky proximity"), 2)
        self.assertEqual(out.count("shared identifier"), 2)
        self.write("two", id="ONE")
        result, out = self.check()
        self.assertEqual(result, 1)
        self.assertIn("duplicate", out)

    def test_orbit_batches(self):
        orbit = dict(a=43, e=0.2, i=7, node=50, peri=20)
        csv = self.findings / "batch.csv"
        csv.write_text("a_au,e,i_deg,node_deg,peri_deg\n43,0.2,7,50,20\n")
        (self.findings / "batch.json").write_text('[{"a":43,"e":0.2,"i":7,"node":50,"peri":20}]')
        for data in [
            dict(orbits=[orbit]), dict(orbits_file="findings/batch.csv"),
            dict(orbits_file="findings/batch.json"),
            dict(el=dict(orbit, M0=60, n=0.1, epoch=2450000), obs_jd=[2450001, 2450002]),
            dict(dots=[[30, 10], [20, 30, 40], {"x": 1, "y": 2, "z": 3}]),
        ]:
            self.write("batch", viewer="solar-orbit", viewer_data=data)
            result, output = self.check()
            self.assertEqual(result, 0, output)

    def test_invalid_orbits(self):
        (self.findings / "bad.csv").write_text("a,e,i,node,peri\n43,nan,7,50,20\n")
        for data in [
            dict(el={}, obs_jd="bad"), dict(orbits=[]), dict(orbits_file="findings/missing.csv"),
            dict(orbits_file="findings/bad.csv"), dict(dots=[[12, 91]]),
        ]:
            self.write("batch", viewer="solar-orbit", viewer_data=data)
            self.assertEqual(self.check()[0], 1)

    def test_coordinates_and_plot_rows(self):
        self.write("demo", viewer="sky-cutout", coords=dict(ra_deg=25, dec_deg=117))
        self.assertEqual(self.check()[0], 1)
        for points, expected in [([[1, 2], [2, 3, 0.4]], 0), (["nonsense"], 1),
                                 ([[1, float("nan")]], 1), ([[True, 2]], 1)]:
            self.write("demo", viewer="graph", plot={"series": [{"label": "Demo", "points": points}]})
            self.assertEqual(self.check()[0], expected)


class CatalogTests(unittest.TestCase):
    def test_host_kind_and_nearby_galaxy(self):
        self.assertFalse(checker.is_host_star_finding({"kind": "hypervelocity-and-runaway-stars"}))
        self.assertTrue(checker.is_host_star_finding({"kind": "rv_candidate"}))
        for otype, dec, expected in [("G", 0.007, "MATCH_FOUND"), ("*", 0, "HOST_CATALOGUED")]:
            data = f"main_id,otype,ra,dec\nExample,{otype},0,{dec}\n"
            with patch.object(checker, "http_get_text", return_value=data):
                self.assertEqual(checker.check_simbad(0, 0, host_star_claim=True)[0], expected)

    def test_fourth_companion_visible(self):
        data = "main_id,otype,ra,dec\na,*,0,0\nb,*,0,.001\nc,*,0,.002\nd,EB*,0,.003\n"
        with patch.object(checker, "http_get_text", return_value=data):
            status, detail = checker.check_simbad(0, 0, host_star_claim=True)
        self.assertEqual(status, "MATCH_FOUND")
        self.assertIn("EB*", detail)

    def test_gaia_requires_complete_search(self):
        header = "source_id,ra,dec\n"
        for data in ["", "<html>error</html>", header + "1,2\n",
                     header + "".join(f"{n},0,0\n" for n in range(101))]:
            with patch.object(checker, "http_get_text", return_value=data):
                self.assertEqual(checker.check_gaia_dr4_exoplanets(0, 0)[0], "UNAVAILABLE")
        with patch.object(checker, "http_get_text", return_value=header):
            self.assertEqual(checker.check_gaia_dr4_exoplanets(0, 0)[0], "CLEAR")

    def test_sixth_gaia_source(self):
        from urllib.parse import unquote_plus
        cone = "source_id,ra,dec\n" + "".join(f"{n},0,0\n" for n in range(1, 7))
        planets = "source_id,gaia_candidate_id,gaia_confirmed_id,solution_type\n6,demo,,orbit\n"
        with patch.object(checker, "http_get_text", side_effect=[cone, planets]) as get:
            self.assertEqual(checker.check_gaia_dr4_exoplanets(0, 0)[0], "MATCH_FOUND")
            self.assertIn("IN (1, 2, 3, 4, 5, 6)", unquote_plus(get.call_args.args[0]))

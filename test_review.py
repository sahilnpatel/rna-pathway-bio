import copy
import io
import json
import os
import unittest
from unittest.mock import patch

import review as engine


def packet():
    return {"stages": {name: {"counts": {"candidate_count": 1},
                              "records": [{"miRNA": "hsa-miR-200a-3p"}]}
                       for name in engine.STAGES}}


def decision(result):
    return {"decision": result, "reason": "Checked scope."}


class AuditTests(unittest.TestCase):
    @patch.object(engine, "_ask")
    def test_revisit_stage_without_changing_data(self, ask):
        ask.side_effect = [decision("accept"), decision("revise")] + [decision("accept")] * 7
        source = packet()
        original = copy.deepcopy(source)
        result = engine.review(source)
        self.assertEqual(result["status"], "reviewed")
        self.assertEqual(len(result["history"]), 4)
        self.assertEqual(source, original)
        self.assertIsNotNone(ask.call_args_list[2].args[3]["revision_request"])
        self.assertEqual(ask.call_args_list[-1].args[1], "xhigh")

    @patch.object(engine, "_ask", return_value=decision("revise"))
    def test_bounded(self, ask):
        result = engine.review(packet())
        self.assertEqual(result["status"], "held")
        self.assertEqual(ask.call_count, 4)

    @patch.object(engine, "_ask", return_value=decision("hold"))
    def test_critic_cannot_override_evidence_hold(self, ask):
        self.assertEqual(engine.review(packet())["status"], "held")
        self.assertEqual(ask.call_count, 2)

    @patch.object(engine, "_ask")
    def test_rejects_sample_level_packet(self, ask):
        source = packet()
        source["stages"]["inference"]["records"] = [{"sample_id": "patient123"}]
        self.assertEqual(engine.review(source)["status"], "held")
        ask.assert_not_called()

    @patch.object(engine, "_ask")
    def test_supervisor_cannot_edit_evidence(self, ask):
        ask.side_effect = [decision("accept")] * 6 + [decision("hold")]
        self.assertEqual(engine.review(packet())["status"], "held")

    @patch.dict(os.environ, {"OPENAI_API_KEY": "test"})
    @patch("urllib.request.urlopen")
    def test_incomplete_service_response(self, urlopen):
        urlopen.return_value = io.BytesIO(json.dumps({"status": "incomplete"}).encode())
        result = engine.review(packet())
        self.assertEqual(result["status"], "held")
        self.assertIn("incomplete", result["reason"])

    @patch.dict(os.environ, {"OPENAI_API_KEY": ""})
    def test_missing_key_is_explicit(self):
        self.assertIn("OPENAI_API_KEY", engine.review(packet())["reason"])


if __name__ == "__main__":
    unittest.main()

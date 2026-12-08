"""Pure-Python scaffold tests; NOT a substitute for Qiskit experiment validation."""
import csv
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from analyze_pilot import auc_between, calibrated_operating_point, transformed_purity
from pilot_compiler_extension import (
    load_manifest, instruction_signature, exact_output_probs, total_variation,
    ois_exact, make_case,
)
import numpy as np
from scipy.spatial.distance import jensenshannon


class MockBit:
    def __init__(self, index): self.index = index


class MockOp:
    def __init__(self, name):
        self.name = name
        self.params = []


class MockCircuit:
    num_clbits = 2
    num_qubits = 2
    def __init__(self):
        self.data = [SimpleNamespace(operation=MockOp('measure'), qubits=(MockBit(0),), clbits=(MockBit(1),)),
                     SimpleNamespace(operation=MockOp('measure'), qubits=(MockBit(1),), clbits=(MockBit(0),))]
    def find_bit(self, bit): return SimpleNamespace(index=bit.index)
    def remove_final_measurements(self, inplace=False): return SimpleNamespace(data=[])


class MockStatevector:
    @classmethod
    def from_instruction(cls, stripped): return cls()
    def probabilities(self): return np.array([0, 1, 0, 0])  # q0=1 -> c1=1 -> output index 2


class ScaffoldTests(unittest.TestCase):
    def test_bit_mapping_survives_qubit_swap(self):
        result = exact_output_probs(MockCircuit(), np, MockStatevector)
        self.assertEqual(list(result), [0.0, 0.0, 1.0, 0.0])

    def test_total_variation_and_jsd(self):
        p = np.array([1, 0]); q = np.array([0, 1])
        self.assertEqual(total_variation(p, q, np), 1.0)
        self.assertAlmostEqual(ois_exact(p, q, jensenshannon), 0.0, places=12)

    def test_score_pair_contract(self):
        a = MockCircuit(); b = MockCircuit()
        out = make_case('compiler_benign_cross_stage', 'c', 'a', 'f', 'optimize_1', 0,
                        a, b, np.array([1, 0]), np.array([1, 0]), np, jensenshannon,
                        lambda x,y: {k: 0.85 for k in ('SIS','CISS','GSS','EJS','GES','GED')})
        self.assertEqual(out['metric_status'], 'COMPLETED')
        self.assertEqual(out['score_CISS'], .85)
        self.assertFalse(out['circuit_representation_changed'])

    def test_manifest_path_resolution(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)
            (p/'one.qasm').write_text('OPENQASM 2.0;')
            with (p/'refs.csv').open('w', newline='') as f:
                w=csv.writer(f)
                w.writerow(('circuit_id','algorithm_id','family','qasm_path'))
                w.writerow(('c1','a1','test','one.qasm'))
            rows=load_manifest(p/'refs.csv',('circuit_id','algorithm_id','family','qasm_path'))
            self.assertEqual(len(rows),1)
            self.assertEqual(rows[0]['_resolved_path'], str((p/'one.qasm').resolve()))

    def test_auc(self):
        self.assertEqual(auc_between([.1,.2],[.8,.9]),1.0)

    def test_grouped_holdout_calibration(self):
        rows=[]
        for k in range(8):
            for _ in range(3):
                rows.append(dict(algorithm_id=str(k), case_type='compiler_benign_cross_stage',
                                 metric_status='COMPLETED', score_GES='.9', behavioral_change_at_0_95='False'))
                rows.append(dict(algorithm_id=str(k), case_type='compiled_mutant_cross_stage',
                                 metric_status='COMPLETED', score_GES='.1', behavioral_change_at_0_95='True'))
        summary=calibrated_operating_point(rows,'GES','compiler_benign_cross_stage',
                    'compiled_mutant_cross_stage',n_splits=100)
        self.assertEqual(summary['status'],'DESCRIPTIVE_PILOT_ONLY')
        self.assertEqual(summary['held_out_sensitivity_mean'],1.0)
        self.assertEqual(summary['held_out_fpr_mean'],0.0)

    def test_purity_counts(self):
        s=transformed_purity([dict(case_type='compiler_benign_cross_stage',
            observationally_equivalent_1e_8='True',circuit_representation_changed='True',metric_status='NOT_AVAILABLE')])
        self.assertEqual(s['representation_changed_controls'],1)
        self.assertEqual(s['behavior_mismatch_controls'],0)

if __name__=='__main__': unittest.main(verbosity=2)

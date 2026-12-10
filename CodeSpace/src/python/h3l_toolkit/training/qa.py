"""Score-efficiency quality checks and completed training-product inventory."""


from pathlib import Path

import numpy as np
import hipe4ml.analysis_utils as au


class TrainingQAMixin:
    @staticmethod
    def _valid_output_file(path):
        try:
            path = Path(path)
            return path.exists() and path.is_file() and path.stat().st_size > 0
        except Exception:
            return False

    def _has_completed_training_outputs(self, label):
        label = f"{label}{self.matter_suffix}"
        required = [
            self.snapshot_dir / f"data_{label}.root",
            self.snapshot_dir / f"mc_{label}.root",
            self.models_dir / f"Model_BDT_{label}.json",
            self.models_dir / f"Model_BDT_{label}.pkl",
            self.WP_dir / f"score_efficiency_array_{label}.txt",
        ]
        return all(self._valid_output_file(path) for path in required)

    def _derive_score_efficiency_array(self, test_labels, y_pred_test, train_labels, y_pred_train, effi_arr, pretty_label):
        try:
            score_arr = au.score_from_efficiency_array(test_labels, y_pred_test, effi_arr)
            score_arr = np.asarray(score_arr, dtype=float)
            if score_arr.size == effi_arr.size and np.all(np.isfinite(score_arr)):
                return score_arr
            print(f"Warning: invalid hipe4ml score-efficiency array for {pretty_label}.")
        except Exception as e:
            print(f"Warning: failed to derive score-efficiency array with hipe4ml for {pretty_label}: {e}")
        return np.array([])

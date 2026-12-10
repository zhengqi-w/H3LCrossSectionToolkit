"""Model fitting and its interleaved diagnostic plots, kept in original order."""


import numpy as np
import matplotlib.pyplot as plt
import xgboost as xgb
from hipe4ml.model_handler import ModelHandler
import hipe4ml.analysis_utils as au
import hipe4ml.plot_utils as pu


class FittingMixin:
    def _load_existing_model_handler(self, label):
        label = f"{label}{self.matter_suffix}"
        model_path = self.models_dir / f"Model_BDT_{label}.pkl"
        if not self._valid_output_file(model_path):
            return None
        try:
            model_hdl = ModelHandler()
            model_hdl.load_model_handler(str(model_path))
            return model_hdl
        except Exception as e:
            print(f"Warning: failed to load existing model handler for {label}: {e}")
            return None

    def _train_and_save_model_per_bin(self, bin_mc_hdl, bin_data_hdl, label, pretty_label, active_cfg=None):
        active_cfg = active_cfg or self._active_training_config(None)
        training_variables = active_cfg['training_variables']

        if self.make_training_qa:
            distr = pu.plot_distr([bin_mc_hdl, bin_data_hdl], training_variables + ["fMassH3L"], bins=self.qa_plot_bins, labels=['Signal',"Background"],colors=["red","blue"], log=True, density=True, figsize=(18, 13), alpha=0.5, grid=False)
            plt.subplots_adjust(left=0.06, bottom=0.06, right=0.99, top=0.96, hspace=0.55, wspace=0.55)
            plt.savefig(f"{self.QA_dir}/features_distributions_{label}.pdf", bbox_inches='tight')
            plt.close("all")
            corr = pu.plot_corr([bin_mc_hdl,bin_data_hdl], training_variables + ["fMassH3L"], ['Signal',"Background"])
            corr[0].savefig(f"{self.QA_dir}/correlations_mc_{label}.pdf", bbox_inches='tight')
            corr[1].savefig(f"{self.QA_dir}/correlations_data_{label}.pdf", bbox_inches='tight')
            plt.close("all")

        effi_arr = np.unique(np.round(np.linspace(active_cfg['efficiency_min'], active_cfg['efficiency_max'], active_cfg['npoints_for_effi']), 3))
        if effi_arr.size < active_cfg['npoints_for_effi']:
            print(f"Warning: rounded efficiency grid has {effi_arr.size} unique points instead of {active_cfg['npoints_for_effi']}.")

        model_hdl = None
        train_test_data = None
        train_features = train_labels = test_features = test_labels = None
        y_pred_test = y_pred_train = None
        score_arr = np.array([])
        max_attempts = active_cfg['score_efficiency_max_retrain_attempts']
        base_random_state = int(self.random_state)
        base_hyperparams = dict(active_cfg['hyperparams'])
        optimized_hyperparams = None

        for attempt in range(max_attempts):
            attempt_no = attempt + 1
            attempt_random_state = base_random_state + attempt
            try:
                train_test_data = au.train_test_generator(
                    [bin_mc_hdl, bin_data_hdl], [1, 0],
                    test_size=active_cfg['test_set_size'],
                    random_state=attempt_random_state)
            except Exception as e:
                msg = f"Failed to generate train/test for {pretty_label} (attempt {attempt_no}/{max_attempts}): {e}"
                print(msg)
                self.training_failures.append(msg)
                return

            train_features = train_test_data[0]
            train_labels = train_test_data[1]
            test_features = train_test_data[2]
            test_labels = train_test_data[3]

            try:
                if optimized_hyperparams is None:
                    optimized_hyperparams = self._optimize_hyperparams(
                        train_test_data, training_variables, base_hyperparams,
                        active_cfg, label, pretty_label, attempt_random_state)
                model_hdl = ModelHandler(xgb.XGBClassifier(), training_variables)
                attempt_hyperparams = dict(optimized_hyperparams)
                if 'seed' in attempt_hyperparams:
                    attempt_hyperparams['seed'] = int(attempt_hyperparams['seed']) + attempt
                else:
                    attempt_hyperparams['seed'] = attempt_random_state
                if 'random_state' in attempt_hyperparams:
                    attempt_hyperparams['random_state'] = int(attempt_hyperparams['random_state']) + attempt
                model_hdl.set_model_params(attempt_hyperparams)
                model_hdl.train_test_model(train_test_data, False, output_margin=True)
            except Exception as e:
                msg = f"Training failed for {pretty_label} (attempt {attempt_no}/{max_attempts}): {e}"
                print(msg)
                self.training_failures.append(msg)
                return

            y_pred_test = model_hdl.predict(test_features, output_margin=True)
            y_pred_train = model_hdl.predict(train_features, output_margin=True)
            score_arr = self._derive_score_efficiency_array(
                test_labels, y_pred_test, train_labels, y_pred_train, effi_arr,
                f"{pretty_label} attempt {attempt_no}/{max_attempts}")
            if score_arr.size > 0:
                if attempt > 0:
                    print(f"Info: score-efficiency array recovered after retraining {pretty_label} on attempt {attempt_no}/{max_attempts}.")
                break
            if attempt + 1 < max_attempts:
                print(f"Warning: retrying training for {pretty_label} because score-efficiency array generation failed ({attempt_no}/{max_attempts}).")

        if self.make_training_qa and model_hdl is not None and train_test_data is not None:
            bdt_out_plot = pu.plot_output_train_test(model_hdl, train_test_data, self.qa_plot_bins, True, ["Background", "Signal"], True, density=True)
            bdt_out_plot.savefig(f"{self.QA_dir}/bdt_output_{label}.pdf")
            plt.close("all")

            plt.hist(y_pred_test[test_labels==0], bins=self.qa_plot_bins, label='background', alpha=0.5, density=True)
            plt.hist(y_pred_test[test_labels==1], bins=self.qa_plot_bins, label='signal', alpha=0.5, density=True)
            plt.xlabel("test BDT_score")
            plt.legend()
            plt.tight_layout()
            plt.savefig(f"{self.QA_dir}/testset_score_distribution_split_{label}.pdf")
            plt.close("all")
            roc_plot = pu.plot_roc_train_test(test_labels, y_pred_test, train_labels, y_pred_train)
            roc_plot.savefig(f"{self.QA_dir}/roc_test_vs_train_{label}.pdf")
            plt.close("all")

        if score_arr.size > 0:
            score_eff_path = self.WP_dir / f"score_efficiency_array_{label}.txt"
            np.savetxt(score_eff_path, np.column_stack((score_arr, effi_arr)))
            self.score_efficiency_files.append(str(score_eff_path))
            plt.figure(figsize=(7,5))
            plt.plot(score_arr, effi_arr, marker='o', linestyle='-', color='C0')
            plt.xlabel('BDT score')
            plt.ylabel('BDT efficiency')
            plt.title(f'Efficiency vs Score  {pretty_label}')
            plt.grid(True, linestyle='--', alpha=0.5)
            plt.savefig(f"{self.QA_dir}/efficiency_vs_score_{label}.pdf", bbox_inches='tight')
            plt.close("all")
        else:
            msg = f"No score array available to plot/save for {pretty_label} ({label}) after {max_attempts} training attempt(s)."
            print(msg)
            self.training_failures.append(msg)

        model_name = f"Model_BDT_{label}.json"
        model_name_pkl = f"Model_BDT_{label}.pkl"
        model_path = f"{self.models_dir}/{model_name}"
        model_path_pkl = f"{self.models_dir}/{model_name_pkl}"
        model_hdl.dump_model_handler(model_path_pkl)
        try:
            model_org = model_hdl.get_original_model()
            booster = model_org.get_booster()
            booster.save_model(model_path)
            print(f"Saved model via ModelHandler: {model_name}")
        except Exception as e:
            msg = f"Failed to save model for {pretty_label}: {e}"
            print(f"ERROR: {msg}")
            self.training_failures.append(msg)
        
        return model_hdl

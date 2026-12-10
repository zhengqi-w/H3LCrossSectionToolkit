"""Optional seeded Optuna hyperparameter search and its existing QA record."""


import json

import xgboost as xgb
from sklearn.metrics import roc_auc_score

try:
    import optuna
except Exception:
    optuna = None


class OptimizationMixin:
    def _optimize_hyperparams(self, train_test_data, training_variables, base_hyperparams, active_cfg, label, pretty_label, seed):
        if not active_cfg.get('use_optuna', False):
            return dict(base_hyperparams)
        if optuna is None:
            raise RuntimeError("Optuna optimization requested but optuna is not available in this Python environment.")

        opt_cfg = active_cfg.get('optuna', {})
        n_trials = int(opt_cfg.get('n_trials', 20))
        timeout = opt_cfg.get('timeout', 300)
        timeout = None if timeout in (None, 0, "none", "None") else int(timeout)
        direction = str(opt_cfg.get('direction', 'maximize'))
        metric = str(opt_cfg.get('metric', 'auc')).lower()
        if metric != 'auc':
            raise ValueError(f"Unsupported Optuna metric '{metric}'. Currently only 'auc' is implemented.")

        train_features, train_labels = train_test_data[0], train_test_data[1]
        test_features, test_labels = train_test_data[2], train_test_data[3]
        base = dict(base_hyperparams)
        fixed = {k: v for k, v in base.items() if k not in {
            'max_depth', 'learning_rate', 'n_estimators', 'min_child_weight',
            'subsample', 'colsample_bytree', 'gamma', 'min_split_loss',
            'reg_alpha', 'reg_lambda'
        }}
        fixed.setdefault('tree_method', opt_cfg.get('tree_method', base.get('tree_method', 'hist')))
        fixed.setdefault('eval_metric', 'logloss')
        fixed.setdefault('n_jobs', int(opt_cfg.get('n_jobs', 4)))
        fixed.setdefault('random_state', seed)
        fixed.setdefault('seed', seed)

        def objective(trial):
            params = dict(fixed)
            params.update({
                'max_depth': trial.suggest_int('max_depth', int(opt_cfg.get('max_depth_min', 3)), int(opt_cfg.get('max_depth_max', 8))),
                'learning_rate': trial.suggest_float('learning_rate', float(opt_cfg.get('learning_rate_min', 0.015)), float(opt_cfg.get('learning_rate_max', 0.12)), log=True),
                'n_estimators': trial.suggest_int('n_estimators', int(opt_cfg.get('n_estimators_min', 300)), int(opt_cfg.get('n_estimators_max', 1400),), step=int(opt_cfg.get('n_estimators_step', 100))),
                'min_child_weight': trial.suggest_float('min_child_weight', float(opt_cfg.get('min_child_weight_min', 1.0)), float(opt_cfg.get('min_child_weight_max', 10.0))),
                'subsample': trial.suggest_float('subsample', float(opt_cfg.get('subsample_min', 0.60)), float(opt_cfg.get('subsample_max', 0.95))),
                'colsample_bytree': trial.suggest_float('colsample_bytree', float(opt_cfg.get('colsample_bytree_min', 0.60)), float(opt_cfg.get('colsample_bytree_max', 1.00))),
                'gamma': trial.suggest_float('gamma', float(opt_cfg.get('gamma_min', 0.0)), float(opt_cfg.get('gamma_max', 5.0))),
                'reg_alpha': trial.suggest_float('reg_alpha', float(opt_cfg.get('reg_alpha_min', 0.0)), float(opt_cfg.get('reg_alpha_max', 2.0))),
                'reg_lambda': trial.suggest_float('reg_lambda', float(opt_cfg.get('reg_lambda_min', 0.5)), float(opt_cfg.get('reg_lambda_max', 5.0))),
            })
            params['min_split_loss'] = params['gamma']
            model = xgb.XGBClassifier(**params)
            model.fit(train_features[training_variables], train_labels)
            pred = model.predict_proba(test_features[training_variables])[:, 1]
            return roc_auc_score(test_labels, pred)

        sampler = optuna.samplers.TPESampler(seed=seed)
        pruner = optuna.pruners.MedianPruner(n_startup_trials=max(5, min(10, n_trials // 2)))
        study = optuna.create_study(direction=direction, sampler=sampler, pruner=pruner)
        print(f"[Optuna] Optimizing {pretty_label}: n_trials={n_trials}, timeout={timeout}, metric={metric}")
        study.optimize(objective, n_trials=n_trials, timeout=timeout, show_progress_bar=False)
        best = dict(base)
        best.update(study.best_params)
        if 'gamma' in best:
            best['min_split_loss'] = best['gamma']
        best.setdefault('tree_method', fixed.get('tree_method', 'hist'))
        best['seed'] = seed
        best['random_state'] = seed
        best.setdefault('eval_metric', 'logloss')

        optuna_path = self.QA_dir / f"optuna_best_params_{label}.json"
        with open(optuna_path, 'w') as f:
            json.dump({
                'pretty_label': pretty_label,
                'best_value': study.best_value,
                'best_params': best,
                'n_trials': len(study.trials),
            }, f, indent=2)
        print(f"[Optuna] Best AUC for {pretty_label}: {study.best_value:.5f}; saved {optuna_path}")
        return best

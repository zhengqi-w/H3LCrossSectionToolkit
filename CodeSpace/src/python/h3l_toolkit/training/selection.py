"""Candidate selections, common-range balancing and period sampling."""


import ROOT
import pandas as pd


def join_selection_parts(*parts):
    clean = []
    for part in parts:
        if part in (None, ''):
            continue
        text = str(part).strip()
        if text:
            clean.append(text)
    if not clean:
        return None
    return ' && '.join(f'({part})' for part in clean)


def _dynamic_its_layer_mode(value):
    text = str(value if value is not None else 'all_outer_no_inner').strip().lower().replace('-', '_')
    aliases = {
        'all_outer_no_inner': 0,
        'outer_all_no_inner': 0,
        'all_outer_and_no_inner': 0,
        'no_inner_all_outer': 0,
        'all_outer': 1,
        'outer_all': 1,
        'any_outer_no_inner': 2,
        'outer_any_no_inner': 2,
        'any_outer_and_no_inner': 2,
        'any_outer': 3,
        'outer_any': 3,
    }
    if text not in aliases:
        raise ValueError(
            "dynamic_its_cluster_selection.layer_mode must be one of "
            "all_outer_no_inner, all_outer, any_outer_no_inner, any_outer"
        )
    return aliases[text]


def _dynamic_its_daughter_mode(value):
    text = str(value if value is not None else 'both').strip().lower().replace('-', '_')
    aliases = {
        'both': 0,
        'all': 0,
        'he3': 1,
        'he': 1,
        'helion': 1,
        'pi': 2,
        'pion': 2,
        'either': 3,
        'any': 3,
    }
    if text not in aliases:
        raise ValueError("dynamic_its_cluster_selection.daughter_mode must be one of both, he3, pi, either")
    return aliases[text]


def build_dynamic_its_selection_expr(selection_cfg):
    block = selection_cfg.get('dynamic_its_cluster_selection', {}) if isinstance(selection_cfg, dict) else {}
    if not isinstance(block, dict) or not bool(block.get('enable', False)):
        return None
    tolerance = float(block.get('tolerance_cm', block.get('tolerance', 0.2)))
    if tolerance < 0:
        raise ValueError('dynamic_its_cluster_selection.tolerance_cm must be non-negative')
    layer_mode = _dynamic_its_layer_mode(block.get('layer_mode', 'all_outer_no_inner'))
    daughter_mode = _dynamic_its_daughter_mode(block.get('daughter_mode', 'both'))
    radius_var = str(block.get('radius_var', 'fDecRad')).strip() or 'fDecRad'
    he_var = str(block.get('he_cluster_var', 'fITSclusterSizesHe')).strip() or 'fITSclusterSizesHe'
    pi_var = str(block.get('pi_cluster_var', 'fITSclusterSizesPi')).strip() or 'fITSclusterSizesPi'
    return (
        "Physics::ITSClusterSelection::PassCandidate("
        f"{he_var}, {pi_var}, {radius_var}, {tolerance:.16g}, {layer_mode}, {daughter_mode})"
    )


class SelectionMixin:
    @staticmethod
    def _reweight_pt_spectrum(df, var, distribution):
        dist_global_name = '__rw_pt_reweight'
        distribution.SetName(dist_global_name)
        try:
            ROOT.gDirectory.Add(distribution)
        except Exception:
            pass

        max_bw = float(distribution.GetMaximum())
        if max_bw <= 0:
            raise ValueError('The provided distribution has non-positive maximum.')

        expr = (
            '(((gRandom->Uniform()) > ((TF1*)gDirectory->Get("{name}"))->Eval({var})/{max_bw}) ? -1 : 1)'
        ).format(name=dist_global_name, var=var, max_bw=max_bw)
        return df.Define('rej', expr)

    @staticmethod
    def _cut_elements_to_same_range(handler1, handler2, element_names):
        if isinstance(element_names, str):
            element_names = [element_names]

        df1 = handler1.get_data_frame()
        df2 = handler2.get_data_frame()

        for element_name in element_names:
            cut_min = max(df1[element_name].min(), df2[element_name].min())
            cut_max = min(df1[element_name].max(), df2[element_name].max())

            df1 = df1[(df1[element_name] >= cut_min) & (df1[element_name] <= cut_max)]
            df2 = df2[(df2[element_name] >= cut_min) & (df2[element_name] <= cut_max)]
            print(f"Applied cut to {element_name}: range [{cut_min}, {cut_max}]")

        if 'fCt' in df1.columns and 'fCt' in df2.columns:
            df1 = df1[df1['fCt'] < 50]
            df2 = df2[df2['fCt'] < 50]
            print("Applied additional cut: fCt < 50")

        handler1.set_data_frame(df1)
        handler2.set_data_frame(df2)

    def _balance_and_prepare(self, bin_mc_hdl, bin_data_hdl, training_variables=None, bkg_fraction_max=None):
        training_variables = training_variables or self.training_variables
        bkg_fraction_max = self.bkg_fraction_max if bkg_fraction_max is None else bkg_fraction_max
        if not self.use_calibrated_tpc_nsigma:
            df_mcH = bin_mc_hdl.get_data_frame()
            df_mcH['fNSigmaHe'] = df_mcH['fNSigmaHe'] - df_mcH['fNSigmaHe'].mean()
            bin_mc_hdl.set_data_frame(df_mcH)
            df_dataH = bin_data_hdl.get_data_frame()
            mask = (df_dataH['fNSigmaHe'] > -2) & (df_dataH['fNSigmaHe'] < 1)
            if mask.any():
                mean_shift = df_dataH.loc[mask, 'fNSigmaHe'].mean()
            else:
                mean_shift = df_dataH['fNSigmaHe'].mean()
            df_dataH['fNSigmaHe'] = df_dataH['fNSigmaHe'] - mean_shift
            bin_data_hdl.set_data_frame(df_dataH)

        try:
            df_mc_before_range = bin_mc_hdl.get_data_frame().copy()
            df_data_before_range = bin_data_hdl.get_data_frame().copy()
            self._cut_elements_to_same_range(bin_mc_hdl, bin_data_hdl, training_variables)
            if len(bin_mc_hdl) < 20 or len(bin_data_hdl) < 20:
                print(
                    "Warning: common-range cuts left too few candidates "
                    f"(MC={len(bin_mc_hdl)}, Data={len(bin_data_hdl)}); "
                    "falling back to pre-range-cut samples."
                )
                if 'fCt' in df_mc_before_range.columns:
                    df_mc_before_range = df_mc_before_range[df_mc_before_range['fCt'] < 50]
                if 'fCt' in df_data_before_range.columns:
                    df_data_before_range = df_data_before_range[df_data_before_range['fCt'] < 50]
                bin_mc_hdl.set_data_frame(df_mc_before_range)
                bin_data_hdl.set_data_frame(df_data_before_range)
            if self.period_weight_mode == 'equal_period':
                self._equalize_periods(bin_mc_hdl)
                self._equalize_periods(bin_data_hdl)
            if bkg_fraction_max is not None and len(bin_data_hdl) > bkg_fraction_max * len(bin_mc_hdl):
                bin_data_hdl.shuffle_data_frame(size=int(bkg_fraction_max * len(bin_mc_hdl)), inplace=True, random_state=self.random_state)
        except Exception as e:
            print(f"Warning during balancing: {e}")

        return bin_mc_hdl, bin_data_hdl

    def _equalize_periods(self, handler):
        df = handler.get_data_frame()
        if 'fPeriodIndex' not in df.columns or df.empty:
            return
        counts = df.groupby('fPeriodIndex').size()
        if counts.empty:
            return
        target = int(counts.min())
        if target <= 0:
            return
        pieces = []
        for _, group in df.groupby('fPeriodIndex'):
            pieces.append(group.sample(n=min(target, len(group)), random_state=self.random_state))
        if pieces:
            out = pd.concat(pieces, ignore_index=True).sample(frac=1.0, random_state=self.random_state).reset_index(drop=True)
            handler.set_data_frame(out)

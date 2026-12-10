"""ROOT input chains, per-bin snapshots, ordered merging and prediction I/O."""


from pathlib import Path

import ROOT
import numpy as np
import pandas as pd
import uproot
from hipe4ml.tree_handler import TreeHandler

from ..config import toolkit_root


def _canonical_input_columns(rdf):
    header = toolkit_root() / 'include' / 'h3l' / 'data' / 'ColumnAliases.h'
    if not header.is_file():
        raise FileNotFoundError(f"Missing input-column alias header: {header}")
    if not ROOT.gInterpreter.Declare(f'#include "{header}"'):
        raise RuntimeError(f"Cannot declare input-column aliases: {header}")
    return ROOT.GeneralHelper.AddCanonicalColumnAliases(ROOT.RDF.AsRNode(rdf))


class SnapshotMixin:
    @staticmethod
    def _load_all_trees_to_chain(file_handle, chain, treename='O2hypcands'):
        if not file_handle or file_handle.IsZombie():
            raise RuntimeError("Cannot open ROOT input file")

        for key in file_handle.GetListOfKeys():
            name_key = key.GetName()
            if 'DF_' not in name_key:
                continue
            obj = key.ReadObj()
            if not obj or not obj.InheritsFrom('TDirectory'):
                continue
            tree = obj.Get(treename)
            if tree and tree.InheritsFrom('TTree'):
                chain.Add(f"{file_handle.GetName()}/{name_key}/{treename}")
        return ROOT.RDataFrame(chain)

    def _make_ready_rdf(self, root_path, tree_name, is_mc=False, period_tag=None):
        chain = ROOT.TChain(tree_name)
        root_file = ROOT.TFile.Open(str(root_path))
        self._opened_files.append(root_file)
        rdf = self._load_all_trees_to_chain(root_file, chain, tree_name)
        self._chains.append(chain)
        rdf = _canonical_input_columns(rdf)
        rdf = self._correct_and_convert_df(rdf, calibrate_he3_pt=False, isMC=is_mc, isH4L=False)
        rdf = self._apply_calibrated_tpc_nsigma(rdf, is_mc=is_mc, period_tag=period_tag)
        return self._apply_calibrated_its_nsigma(rdf, is_mc=is_mc, period_tag=period_tag)

    def _make_snapshot_for_bin(self, pt_range=None, ct_range=None, cen_range=None, label=None, active_cfg=None, rad_range=None):
        active_cfg = active_cfg or self._active_training_config(cen_range, pt_range, ct_range, rad_range)
        pt_min, pt_max = pt_range if pt_range else (None, None)
        ct_min, ct_max = ct_range if ct_range else (None, None)
        cen_min, cen_max = cen_range if cen_range else (None, None)
        rad_min, rad_max = rad_range if rad_range else (None, None)

        label = label or self._make_label(pt_range, ct_range, cen_range, rad_range)
        output_label = f"{label}{self.matter_suffix}"

        sel_data_parts = []
        sel_mc_parts = []
        if pt_min is not None and pt_max is not None:
            sel_data_parts.append(f"fPt > {pt_min} && fPt < {pt_max}")
            sel_mc_parts.append(f"{self.mc_pt_bin_var} > {pt_min} && {self.mc_pt_bin_var} < {pt_max}")
        data_ct_var = "fGenCt" if (self.mc_closure_test and self.mc_closure_use_generated_binning) else "fCt"
        data_rad_var = "fGenDecRad" if (self.mc_closure_test and self.mc_closure_use_generated_binning) else "fDecRad"
        if ct_min is not None and ct_max is not None:
            sel_data_parts.append(f"{data_ct_var} > {ct_min} && {data_ct_var} < {ct_max}")
            sel_mc_parts.append(f"fCt > {ct_min} && fCt < {ct_max}")
        if rad_min is not None and rad_max is not None:
            sel_data_parts.append(f"{data_rad_var} > {rad_min} && {data_rad_var} < {rad_max}")
            sel_mc_parts.append(f"fDecRad > {rad_min} && fDecRad < {rad_max}")
        if cen_min is not None and cen_max is not None:
            sel_data_parts.append(f"fCentralityFT0C > {cen_min} && fCentralityFT0C < {cen_max}")
            mc_centrality_range = active_cfg.get('mc_centrality_range', None)
            if isinstance(mc_centrality_range, (list, tuple)) and len(mc_centrality_range) == 2:
                sel_mc_parts.append(f"fCentralityFT0C > {mc_centrality_range[0]} && fCentralityFT0C < {mc_centrality_range[1]}")
            elif not active_cfg.get('mc_use_full_centrality', False):
                sel_mc_parts.append(f"fCentralityFT0C > {cen_min} && fCentralityFT0C < {cen_max}")
        if self.use_split_matter_antimatter and self.is_matter == 'matter':
            sel_data_parts.append("fIsMatter > 0")
            sel_mc_parts.append("fIsMatter > 0")
        elif self.use_split_matter_antimatter and self.is_matter == 'antimatter':
            sel_data_parts.append("fIsMatter <= 0")
            sel_mc_parts.append("fIsMatter <= 0")

        sel_data = " && ".join(sel_data_parts) if sel_data_parts else "1"
        sel_mc = " && ".join(sel_mc_parts) if sel_mc_parts else "1"
        if self.mc_closure_test:
            sel_data = f"({sel_data}) && fIsReco == 1"
        sel_mc = sel_mc + " && fIsReco == 1"  # ensure only reconstructed MC is used for training

        data_root = self.snapshot_dir / f"data_{output_label}.root"
        mc_root   = self.snapshot_dir / f"mc_{output_label}.root"

        if self.period_rdfs:
            data_parts = []
            mc_parts = []
            snapshot_errors = []
            for iper, period in enumerate(self.period_rdfs):
                tag = period['tag']
                safe_tag = ''.join(c if c.isalnum() or c in ('_', '-') else '_' for c in tag)
                data_part = self.snapshot_dir / f"data_{output_label}__{safe_tag}.root"
                mc_part = self.snapshot_dir / f"mc_{output_label}__{safe_tag}.root"
                try:
                    if data_part.exists():
                        data_part.unlink()
                    data_node = period['data_rdf'].Filter(sel_data).Define('fPeriodIndex', str(iper))
                    data_cols = list(self.data_columns) + ['fPeriodIndex']
                    if self.mc_closure_test:
                        data_node = data_node.Define('model_output', '1.0')
                        data_cols.append('model_output')
                    data_node.Snapshot(self.tree_name_data, str(data_part), data_cols)
                    if data_part.exists():
                        data_parts.append(data_part)
                        print(f"Saved period data snapshot: {data_part}")
                    else:
                        snapshot_errors.append(f'Missing period data snapshot for {label}/{tag}: {data_part}')
                except Exception as e:
                    print(f"Warning: period data snapshot failed for {label}/{tag}: {e}")
                    snapshot_errors.append(f'Period data snapshot failed for {label}/{tag}: {e}')
                try:
                    if mc_part.exists():
                        mc_part.unlink()
                    period['mc_rdf'].Filter(sel_mc).Define('fPeriodIndex', str(iper)).Snapshot(
                        self.tree_name_mc, str(mc_part), self.mc_columns + ['fPeriodIndex'])
                    if mc_part.exists():
                        mc_parts.append(mc_part)
                        print(f"Saved period MC snapshot: {mc_part}")
                    else:
                        snapshot_errors.append(f'Missing period MC snapshot for {label}/{tag}: {mc_part}')
                except Exception as e:
                    print(f"Warning: period MC snapshot failed for {label}/{tag}: {e}")
                    snapshot_errors.append(f'Period MC snapshot failed for {label}/{tag}: {e}')

            try:
                if snapshot_errors:
                    raise RuntimeError('Refusing incomplete multi-period snapshots: ' + '; '.join(snapshot_errors))
                self._merge_period_snapshots(data_parts, data_root, self.tree_name_data)
                self._merge_period_snapshots(mc_parts, mc_root, self.tree_name_mc)
            finally:
                self._cleanup_period_snapshots(data_parts + mc_parts)
            return data_root if data_root.exists() else None, mc_root if mc_root.exists() else None

        try:
            if data_root.exists():
                data_root.unlink()
            data_node = self.data_rdf.Filter(sel_data)
            data_cols = list(self.data_columns)
            if self.mc_closure_test:
                data_node = data_node.Define('model_output', '1.0')
                data_cols.append('model_output')
            data_node.Snapshot(self.tree_name_data, str(data_root), data_cols)
            print(f"Saved data snapshot: {data_root}")
        except Exception as e:
            raise RuntimeError(f'Data snapshot failed for {label}: {e}') from e

        try:
            if mc_root.exists():
                mc_root.unlink()
            self.mc_rdf.Filter(sel_mc).Snapshot(self.tree_name_mc, str(mc_root), self.mc_columns)
            print(f"Saved MC snapshot: {mc_root}")
        except Exception as e:
            raise RuntimeError(f'MC snapshot failed for {label}: {e}') from e

        if not data_root.exists() or not mc_root.exists():
            raise RuntimeError(f'Missing data or MC snapshot for {label}.')
        return data_root if data_root.exists() else None, mc_root if mc_root.exists() else None

    @staticmethod
    def _merge_period_snapshots(input_paths, output_path, tree_name):
        frames = []
        for path in input_paths:
            try:
                with uproot.open(str(path)) as f:
                    if tree_name not in f:
                        raise RuntimeError(f'Tree {tree_name} not found in {path}')
                    frames.append(f[tree_name].arrays(library='pd'))
            except Exception as e:
                raise RuntimeError(f'Failed to read required period snapshot {path}: {e}') from e
        if not frames:
            raise RuntimeError(f'No period snapshots to merge for {output_path}')
        df = pd.concat(frames, ignore_index=True, sort=False)
        arrays = {col: df[col].to_numpy() for col in df.columns}
        if output_path.exists():
            output_path.unlink()
        with uproot.recreate(str(output_path)) as f:
            f[tree_name] = arrays
        print(f"Saved merged multi-period snapshot: {output_path} ({len(df)} rows)")

    @staticmethod
    def _cleanup_period_snapshots(input_paths):
        for path in input_paths:
            try:
                if path.exists():
                    path.unlink()
                    print(f"Removed temporary period snapshot: {path}")
            except Exception as e:
                print(f"Warning: failed to remove temporary period snapshot {path}: {e}")

    def _read_handlers(self, data_root, mc_root):
        bin_data_hdl, bin_mc_hdl = None, None
        try:
            if data_root is not None:
                bin_data_hdl = TreeHandler(data_root, self.tree_name_data)
        except Exception as e:
            print(f"Warning: failed to read data snapshot: {e}")
            bin_data_hdl = None
        try:
            if mc_root is not None:
                bin_mc_hdl = TreeHandler(mc_root, self.tree_name_mc)
        except Exception as e:
            print(f"Warning: failed to read MC snapshot: {e}")
            bin_mc_hdl = None
        return bin_data_hdl, bin_mc_hdl

    def _predict_and_rewrite_data_file(self, data_root_path, model_hdl, column_name="model_output"):
        """
        Apply trained model to the data snapshot (re-open snapshot file), add a column with predictions
        and overwrite the original snapshot root file with the new tree containing the added column.
        Parameters:
          data_root_path: Path or str to the snapshot ROOT file
          model_hdl: trained ModelHandler instance (supports apply_model_handler)
          column_name: name for the prediction column to add
        """
        try:
            data_root_path = Path(data_root_path)
            if not data_root_path.exists():
                print(f"_predict_and_rewrite_data_file: snapshot file not found: {data_root_path}")
                return False
            # Load handler from snapshot file
            try:
                data_hdl = TreeHandler(str(data_root_path), self.tree_name_data)
            except Exception as e:
                print(f"_predict_and_rewrite_data_file: failed to open snapshot with TreeHandler: {e}")
                return False
            # Apply model handler to add prediction column to the internal dataframe
            # shift NsigmaHe
            if not self.use_calibrated_tpc_nsigma:
                try:
                    df = data_hdl.get_data_frame()
                    mask = (df['fNSigmaHe'] > -2) & (df['fNSigmaHe'] < 1)
                    if mask.any():
                        mean_shift = df.loc[mask, 'fNSigmaHe'].mean()
                    else:
                        mean_shift = df['fNSigmaHe'].mean()
                    df['fNSigmaHe'] = df['fNSigmaHe'] - mean_shift
                    data_hdl.set_data_frame(df)
                except Exception as e:
                    print(f"_predict_and_rewrite_data_file: failed to shift fNSigmaHe: {e}")
                    return False
            try:
                num_data_before = len(data_hdl)
                data_hdl.apply_model_handler(model_hdl, column_name=column_name)
                num_data_after = len(data_hdl)
                print("[Info]: ")
                print(f"_predict_and_rewrite_data_file: applied model handler, added column '{column_name}'. Entries before: {num_data_before}, after: {num_data_after} \n")
                print("***********************************")
            except Exception as e:
                print(f"_predict_and_rewrite_data_file: apply_model_handler failed: {e}")
                return False
            # Get augmented pandas DataFrame
            try:
                df_save = data_hdl.get_data_frame()
            except Exception as e:
                print(f"_predict_and_rewrite_data_file: failed to get dataframe from handler: {e}")
                return False
            # Convert pandas dtypes to uproot-friendly type strings
            branches = {}
            arrays = {}
            for col in df_save.columns:
                arr = df_save[col].to_numpy()
                # convert pandas nullable ints to numpy
                if arr.dtype == object:
                    # try to coerce to float
                    try:
                        arr = arr.astype('float64')
                    except Exception:
                        # fallback to string storage not supported by uproot in this simple method
                        print(f"_predict_and_rewrite_data_file: column {col} has object dtype; skipping")
                        continue
                arrays[col] = arr
                if np.issubdtype(arr.dtype, np.floating):
                    branches[col] = 'float64'
                elif np.issubdtype(arr.dtype, np.integer):
                    branches[col] = 'int64'
                elif np.issubdtype(arr.dtype, np.bool_):
                    branches[col] = 'bool'
                else:
                    # fallback to float
                    branches[col] = 'float64'
            # Overwrite the ROOT file: recreate tree with new branches
            try:
                # uproot v4: write a new tree by assigning a dict of arrays
                with uproot.recreate(str(data_root_path)) as f:
                    # ensure arrays have numpy types
                    write_dict = {}
                    for k, arr in arrays.items():
                        # convert pandas/numpy scalars to numpy arrays
                        write_dict[k] = np.asarray(arr)
                    f[self.tree_name_data] = write_dict
                print(f"_predict_and_rewrite_data_file: successfully rewrote snapshot {data_root_path} with column '{column_name}'")
                return True
            except Exception as e:
                print(f"_predict_and_rewrite_data_file: failed to write snapshot via uproot: {e}")
                return False
        except Exception as e:
            print(f"_predict_and_rewrite_data_file: unexpected error: {e}")
            return False

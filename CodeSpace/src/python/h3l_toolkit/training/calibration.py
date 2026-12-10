"""ROOT kinematics and period-specific TPC and ITS response calibration."""


import ROOT

from ..config import toolkit_root


class CalibrationMixin:
    @staticmethod
    def _declare_its_helpers():
        include_path = toolkit_root() / 'include' / 'h3l' / 'physics' / 'Parameters.h'
        if not include_path.exists():
            raise FileNotFoundError(f"Missing physics include header: {include_path}")
        ROOT.gInterpreter.Declare(f'#include "{include_path}"')
        if hasattr(ROOT, 'CountITSHits') and hasattr(ROOT, 'AvgITSClusterSize'):
            return
        helper_path = toolkit_root() / 'include' / 'h3l' / 'physics' / 'ItsResponse.cxx'
        if not helper_path.exists():
            raise FileNotFoundError(f"Missing ITS helper source: {helper_path}")
        with open(helper_path, 'r') as f:
            ROOT.gInterpreter.Declare(f.read())

    def _calibrated_tpc_nsigma_params(self, is_mc=False, period_tag=None):
        key = 'mc' if is_mc else 'data'
        block = {}
        source = 'default'
        if period_tag:
            period_blocks = self.calibrated_tpc_nsigma.get('periods', {})
            if isinstance(period_blocks, dict):
                period_block = period_blocks.get(str(period_tag), {})
                if isinstance(period_block, dict):
                    block = period_block.get(key, {})
                    if not isinstance(block, dict):
                        block = {}
                    elif block:
                        source = f'periods.{period_tag}.{key}'
        if not block:
            block = self.calibrated_tpc_nsigma.get(key, {})
        if not isinstance(block, dict):
            block = {}
        params = block.get('bb_parameters', self.calibrated_tpc_nsigma.get('bb_parameters', None))
        if not isinstance(params, (list, tuple)) or len(params) != 5:
            period_note = f".periods.{period_tag}" if period_tag else ""
            raise ValueError(
                f"calibrated_tpc_nsigma{period_note}.{key}.bb_parameters must contain 5 Bethe-Bloch parameters."
            )
        resolution = float(block.get('resolution', self.calibrated_tpc_nsigma.get('resolution', 0.09)))
        if resolution <= 0:
            period_note = f".periods.{period_tag}" if period_tag else ""
            raise ValueError(f"calibrated_tpc_nsigma{period_note}.{key}.resolution must be positive.")
        print(f"[Info] TPC nSigma calibration source ({key}): {source}")
        return [float(x) for x in params], resolution

    @staticmethod
    def _bb_formula_for_rigidity(var, params):
        p0, p1, p2, p3, p4 = [float(x) for x in params]
        mass = 2.80839160743
        bg = f"(2.0*TMath::Abs({var})/{mass:.12g})"
        beta = f"(({bg})/TMath::Sqrt(1.0+({bg})*({bg})))"
        aa = f"TMath::Power({beta},{p3:.16g})"
        bb = f"TMath::Log({p2:.16g}+TMath::Power(1.0/TMath::Abs({bg}),{p4:.16g}))"
        return f"(({p1:.16g} - ({aa}) - ({bb})) * {p0:.16g} / ({aa}))"

    def _apply_calibrated_tpc_nsigma(self, rdf, is_mc=False, period_tag=None):
        if not self.use_calibrated_tpc_nsigma:
            return rdf
        params, resolution = self._calibrated_tpc_nsigma_params(is_mc=is_mc, period_tag=period_tag)
        cols = list(rdf.GetColumnNames())
        required = ['fTPCmomHe', 'fTPCsignalHe']
        missing = [col for col in required if col not in cols]
        if missing:
            raise RuntimeError(f"Cannot apply calibrated TPC nSigma; missing columns: {missing}")
        expected = self._bb_formula_for_rigidity('fTPCmomHe', params)
        expr = f"static_cast<float>(((fTPCsignalHe - ({expected})) / ({resolution:.16g} * ({expected}))))"
        if 'fNSigmaHe' in cols:
            return rdf.Redefine('fNSigmaHe', expr)
        return rdf.Define('fNSigmaHe', expr)

    def _calibrated_its_nsigma_params(self, is_mc=False, period_tag=None):
        key = 'mc' if is_mc else 'data'
        block = {}
        source = 'default'
        if period_tag:
            period_blocks = self.calibrated_its_nsigma.get('periods', {})
            if isinstance(period_blocks, dict):
                period_block = period_blocks.get(str(period_tag), {})
                if isinstance(period_block, dict):
                    block = period_block.get(key, {})
                    if not isinstance(block, dict):
                        block = {}
                    elif block:
                        source = f'periods.{period_tag}.{key}'
        if not block:
            block = self.calibrated_its_nsigma.get(key, {})
        if not isinstance(block, dict):
            block = {}
        params = block.get('signal_parameters', self.calibrated_its_nsigma.get('signal_parameters', None))
        if not isinstance(params, (list, tuple)) or len(params) != 3:
            period_note = f".periods.{period_tag}" if period_tag else ""
            raise ValueError(
                f"calibrated_its_nsigma{period_note}.{key}.signal_parameters must contain 3 ITS signal parameters."
            )
        resolution = float(block.get('relative_resolution',
                                     self.calibrated_its_nsigma.get('relative_resolution', 0.10)))
        if resolution <= 0:
            period_note = f".periods.{period_tag}" if period_tag else ""
            raise ValueError(f"calibrated_its_nsigma{period_note}.{key}.relative_resolution must be positive.")
        print(f"[Info] ITS nSigma calibration source ({key}): {source}")
        return [float(x) for x in params], resolution

    @staticmethod
    def _its_signal_formula(var, params):
        p0, p1, p2 = [float(x) for x in params]
        mass = 2.80839160743
        bg = f"(TMath::Abs({var})/{mass:.12g})"
        return f"(({p0:.16g}/TMath::Power({bg},{p1:.16g}))+{p2:.16g})"

    def _apply_calibrated_its_nsigma(self, rdf, is_mc=False, period_tag=None):
        cols = list(rdf.GetColumnNames())
        if 'fNSigmaITSHe3' not in cols:
            required_default = ['fAvgClSizeCosLambda', 'fPHe3']
            missing_default = [col for col in required_default if col not in cols]
            if missing_default:
                raise RuntimeError(f"Cannot define default ITS nSigma; missing columns: {missing_default}")
            default_expr = "static_cast<float>(Physics::He3PID::ITSNsigma(fAvgClSizeCosLambda, fPHe3))"
            rdf = rdf.Define('fNSigmaITSHe3', default_expr)
            rdf = rdf.Define('fNSigmaITSHe', 'fNSigmaITSHe3')
            cols = list(rdf.GetColumnNames())
        if not self.use_calibrated_its_nsigma:
            return rdf

        params, resolution = self._calibrated_its_nsigma_params(is_mc=is_mc, period_tag=period_tag)
        required = ['fAvgClSizeCosLambda', 'fPHe3']
        missing = [col for col in required if col not in cols]
        if missing:
            raise RuntimeError(f"Cannot apply calibrated ITS nSigma; missing columns: {missing}")
        expected = self._its_signal_formula('fPHe3', params)
        expr = f"static_cast<float>(((fAvgClSizeCosLambda - ({expected})) / ({resolution:.16g} * ({expected}))))"
        rdf = rdf.Redefine('fNSigmaITSHe3', expr)
        if 'fNSigmaITSHe' in list(rdf.GetColumnNames()):
            return rdf.Redefine('fNSigmaITSHe', 'fNSigmaITSHe3')
        return rdf.Define('fNSigmaITSHe', 'fNSigmaITSHe3')

    @staticmethod
    def _correct_and_convert_df(df, calibrate_he3_pt=False, isMC=False, isH4L=False):
        if not hasattr(df, 'GetColumnNames') or not hasattr(df, 'Define'):
            raise TypeError('Only ROOT.RDataFrame-like input is supported in BDTPreProcess.')

        coloumn_name = list(df.GetColumnNames())
        print('Columns before correction:', coloumn_name)
        if 'fFlags' in coloumn_name:
            df = df.Define('fHePIDHypo', '(int)(fFlags >> 4)') \
                   .Define('fPiPIDHypo', '(int)(fFlags & 0xF)')
        if calibrate_he3_pt:
            df = df.Define(
                'fPtHe3',
                '((fHePIDHypo==6) ? (fPtHe3 + (-0.1286 - 0.1269 * fPtHe3 + 0.06 * fPtHe3*fPtHe3)) '
                ': (fPtHe3 + 2.98019e-02 + 7.66100e-01 * exp(-1.31641e+00 * fPtHe3))))'
            )

        df = df.Define('fPxHe3', 'fPtHe3 * cos(fPhiHe3)') \
               .Define('fPyHe3', 'fPtHe3 * sin(fPhiHe3)') \
               .Define('fPzHe3', 'fPtHe3 * sinh(fEtaHe3)') \
               .Define('fPHe3', 'fPtHe3 * cosh(fEtaHe3)') \
               .Define('fEnHe3', 'sqrt(fPHe3*fPHe3 + 2.8083916*2.8083916)') \
               .Define('fEnHe4', 'sqrt(fPHe3*fPHe3 + 3.7273794*3.7273794)')
        df = df.Define('fPxPi', 'fPtPi * cos(fPhiPi)') \
               .Define('fPyPi', 'fPtPi * sin(fPhiPi)') \
               .Define('fPzPi', 'fPtPi * sinh(fEtaPi)') \
               .Define('fPPi', 'fPtPi * cosh(fEtaPi)') \
               .Define('fEnPi', 'sqrt(fPPi*fPPi + 0.139570*0.139570)')
        df = df.Define('fPx', 'fPxHe3 + fPxPi') \
               .Define('fPy', 'fPyHe3 + fPyPi') \
               .Define('fPz', 'fPzHe3 + fPzPi') \
               .Define('fP', 'sqrt(fPx*fPx + fPy*fPy + fPz*fPz)') \
               .Define('fEn', 'fEnHe3 + fEnPi') \
               .Define('fEn4', 'fEnHe4 + fEnPi')
        df = df.Define('fPt', 'sqrt(fPx*fPx + fPy*fPy)') \
               .Define('fEta', 'acosh(fP / fPt)') \
               .Define('fCosLambda', 'fPt / fP') \
               .Define('fCosLambdaHe', 'fPtHe3 / fPHe3')
        if not isH4L:
            df = df.Define('fDecLen', 'sqrt(fXDecVtx*fXDecVtx + fYDecVtx*fYDecVtx + fZDecVtx*fZDecVtx)') \
                   .Define('fCt', 'fDecLen * 2.99131 / fP')
        else:
            df = df.Define('fDecLen', 'sqrt(fXDecVtx*fXDecVtx + fYDecVtx*fYDecVtx + fZDecVtx*fZDecVtx)') \
                   .Define('fCt', 'fDecLen * 3.922 / fP')
        # Radius is detector-centered; keep flight length and ct PV-relative.
        df = df.Define(
                   'fDecRad',
                   'std::hypot(static_cast<double>(fXDecVtx) + fXPrimVtx, static_cast<double>(fYDecVtx) + fYPrimVtx)'
               ) \
               .Define('fCosPA', '(fPx * fXDecVtx + fPy * fYDecVtx + fPz * fZDecVtx) / (fP * fDecLen)') \
               .Define('fMassH3L', 'sqrt(fEn*fEn - fP*fP)') \
               .Define('fMassH4L', 'sqrt(fEn4*fEn4 - fP*fP)') \
               .Define('fTPCSignMomHe3', 'fTPCmomHe * (-1 + 2*fIsMatter)') \
               .Define('fGloSignMomHe3', 'fPHe3 / 2. * (-1 + 2*fIsMatter)')
        gen_input_columns = ["fGenXDecVtx", "fGenYDecVtx", "fGenZDecVtx", "fGenPt", "fGenEta"]
        has_gen_columns = all(col in coloumn_name for col in gen_input_columns)
        if isMC or has_gen_columns:
            df = df.Define('fGenDecLen', 'sqrt(fGenXDecVtx*fGenXDecVtx + fGenYDecVtx*fGenYDecVtx + fGenZDecVtx*fGenZDecVtx)') \
                   .Define(
                       'fGenDecRad',
                       'std::hypot(static_cast<double>(fGenXDecVtx) + fXPrimVtx, static_cast<double>(fGenYDecVtx) + fYPrimVtx)'
                   ) \
                   .Define('fGenPz', 'fGenPt * sinh(fGenEta)') \
                   .Define('fGenP', 'sqrt(fGenPt*fGenPt + fGenPz*fGenPz)') \
                   .Define('fAbsGenPt', 'abs(fGenPt)')
            if not isH4L:
                df = df.Define('fGenCt', 'fGenDecLen * 2.99131 / fGenP')
            else:
                df = df.Define('fGenCt', 'fGenDecLen * 3.922 / fGenP')

        if 'fITSclusterSizesHe' in coloumn_name and 'fITSclusterSizesPi' in coloumn_name:
            df = df.Define('fAvgClusterSizeHe', 'AvgITSClusterSize(fITSclusterSizesHe)') \
                   .Define('nITSHitsHe', 'CountITSHits(fITSclusterSizesHe)') \
                   .Define('fAvgClusterSizePi', 'AvgITSClusterSize(fITSclusterSizesPi)') \
                   .Define('nITSHitsPi', 'CountITSHits(fITSclusterSizesPi)') \
                   .Define('fAvgClSizeCosLambda', 'fAvgClusterSizeHe * fCosLambdaHe') \
                   .Define('fNSigmaITSHe3', 'static_cast<float>(Physics::He3PID::ITSNsigma(fAvgClSizeCosLambda, fPHe3))') \
                   .Define('fNSigmaITSHe', 'fNSigmaITSHe3')

        colounm_name_after = list(df.GetColumnNames())
        print('Columns after correction:', colounm_name_after)
        return df

# Copyright 2025 Prasanna Pakkiam
# SPDX-License-Identifier: Apache-2.0

import numpy as np
import scipy.optimize
from SQDMetal.Utilities.GenUtilities import GenUtilities


##################################################################################
####################################RESONATORS####################################

class ResonatorBase:
    def get_res_capacitance(self):
        raise NotImplementedError()
    def get_res_inductance(self):
        raise NotImplementedError()
    def get_res_impedance(self):
        raise NotImplementedError()
    def get_res_frequency(self):
        raise NotImplementedError()
    def is_res_parallelLC(self):
        raise NotImplementedError()
    def print(self):
        print("Resonator:")
        print(f"\tFrequency: {GenUtilities.add_units(self.get_res_frequency())}Hz")
        print(f"\tInductance: {GenUtilities.add_units(self.get_res_inductance())}H")
        print(f"\tCapacitance: {GenUtilities.add_units(self.get_res_capacitance())}F")

class ResonatorHalfWave(ResonatorBase):
    def __init__(self, f0, shorted=False, impedance=50):
        self.f0 = f0
        self.Zr = impedance
        self.shorted = shorted
    
    def get_res_capacitance(self):
        if self.shorted:
            #Equivalent to a SERIES RLC
            return 2/(np.pi * self.Zr * 2*np.pi*self.f0)
        else:
            #Equivalent to a PARALLEL RLC
            return np.pi/(2 * self.Zr * 2*np.pi*self.f0)
    
    def get_res_inductance(self):
        if self.shorted:
            #Equivalent to a SERIES RLC
            return (self.Zr*np.pi)/(2 * 2*np.pi*self.f0)
        else:
            #Equivalent to a PARALLEL RLC
            return (2*self.Zr)/(np.pi * 2*np.pi*self.f0)
    
    def get_res_impedance(self):
        return self.Zr
    
    def get_res_frequency(self):
        return self.f0
    
    def is_res_parallelLC(self):
        return not self.shorted

class ResonatorQuarterWave(ResonatorBase):
    def __init__(self, f0, shorted=True, impedance=50):
        self.f0 = f0
        self.Zr = impedance
        self.shorted = shorted
    
    def get_res_capacitance(self):
        if self.shorted:
            #Equivalent to a PARALLEL RLC
            return np.pi/(4 * self.Zr * 2*np.pi*self.f0)
        else:
            #Equivalent to a SERIES RLC
            return 4/(np.pi * self.Zr * 2*np.pi*self.f0)
    
    def get_res_inductance(self):
        if self.shorted:
            #Equivalent to a PARALLEL RLC
            return (4*self.Zr)/(np.pi * 2*np.pi*self.f0)
        else:
            #Equivalent to a SERIES RLC
            return (self.Zr*np.pi)/(4 * 2*np.pi*self.f0)
    
    def get_res_impedance(self):
        return self.Zr
    
    def get_res_frequency(self):
        return self.f0
    
    def is_res_parallelLC(self):
        return self.shorted

class ResonatorLC(ResonatorBase):
    '''
    Lumped-element parallel LC resonator.

    Supply any two of the resonant frequency ``f0`` (in Hertz), the inductance
    ``L`` (in Henry) and the capacitance ``C`` (in Farad); the third is derived
    from ``f0 = 1/(2*pi*sqrt(L*C))``. The equivalent circuit is a parallel LC,
    so the reported capacitance and inductance are the stored ``C`` and ``L``.

    Args:
        f0 (float, optional): Resonant frequency in Hertz.
        L (float, optional): Inductance in Henry.
        C (float, optional): Capacitance in Farad.
    '''
    def __init__(self, f0=None, L=None, C=None):
        if f0 is None:
            assert L is not None and C is not None, "Must supply L and C if omitting f0."
            self.L = L
            self.C = C
            self.f0 = 1/(2*np.pi * np.sqrt(L*C))
        elif L is None:
            assert f0 is not None and C is not None, "Must supply f0 and C if omitting L."
            self.f0 = f0
            self.C = C
            self.L = 1/((2*np.pi*f0)**2 * C)
        elif C is None:
            assert f0 is not None and L is not None, "Must supply f0 and L if omitting C."
            self.f0 = f0
            self.L = L
            self.C = 1/((2*np.pi*f0)**2 * L)
        else:
            assert np.isclose(2*np.pi*f0, 1/np.sqrt(L*C), rtol=1e-12, atol=0), "System overconstrained. Just supply 2 of L, C and F0..."
            self.f0 = f0
            self.L = L
            self.C = C
    
    def get_res_capacitance(self):
        #Parallel LC: the equivalent capacitance is the stored capacitance
        return self.C
    
    def get_res_inductance(self):
        #Parallel LC: the equivalent inductance is the stored inductance
        return self.L
    
    def get_res_impedance(self):
        #Characteristic impedance of the parallel LC tank
        return np.sqrt(self.L/self.C)
    
    def get_res_frequency(self):
        return self.f0
    
    def is_res_parallelLC(self):
        return True


##################################################################################
##################################TRANSMON QUBIT##################################

class TransmonBase:
    def _eff_CJ(self, C_J, C_g, C_r):
        return 0.5 * (2*C_J + 2*C_g/C_r*(C_J+C_r)) / (1+C_g/C_r)
    
    def _eff_Cr(self, C_J, C_g, C_r):
        return 0.5 * (2*C_r + 2*C_g/C_J*(C_J+C_r)) / (1+C_g/C_J)
    
    def _EJ_from_QubitFreqHertz(self, QubiFreqHertz, C_J, C_g, C_r):
        elem = 1.60217663e-19
        h = 6.62607015e-34
        CJeff = self._eff_CJ(C_J, C_g, C_r)
        Ec = elem**2 / (2*CJeff)
        return (QubiFreqHertz * h + Ec)**2 / (8*Ec)
    
    def _g_hertz(self, C_g, C_J, QubiFreqHertz, C_r, L_r):
        elem = 1.60217663e-19
        h = 6.62607015e-34
        Z_0 = 376.730313668
        alpha = 0.0072973525693
        CJeff = self._eff_CJ(C_J, C_g, C_r)
        Ec = elem**2 / (2*CJeff) / h
        E_J_hertz = self._EJ_from_QubitFreqHertz(QubiFreqHertz, C_J, C_g, C_r) / h

        Creff = self._eff_Cr(C_J, C_g, C_r)
        Z_r = np.sqrt(L_r/Creff)
        w_res = 1/np.sqrt(L_r*Creff)

        return (w_res * C_g)/(C_J+C_g/C_r*(C_J+C_r)) * (0.5*E_J_hertz/Ec)**(1/4) * np.sqrt(Z_r/Z_0) * np.sqrt(2*np.pi*alpha) / (2*np.pi)
    
    def _chi_hertz(self, C_g, C_J, QubiFreqHertz, f_res, C_r, L_r):
        elem = 1.60217663e-19
        h = 6.62607015e-34
        g_hertz = self._g_hertz(C_g, C_J, QubiFreqHertz, C_r, L_r)
        CJeff = self._eff_CJ(C_J, C_g, C_r)
        Ec = (2*elem)**2 / (2*CJeff)
        delta = QubiFreqHertz - f_res

        return -(Ec/(4*h) * g_hertz**2) / (delta * (delta - Ec/(4*h)))

    def EJonEC(self, CJeff, fQubitHertz):
        """Return EJ/EC in the leading-order transmon approximation.

        Invert h*f01 = sqrt(8*EJ*EC) - EC with EC = e**2/(2*CJeff).
        This is not an exact charge-basis Hamiltonian solution.
        """
        elem = 1.60217663e-19
        h = 6.62607015e-34
        Ec = (elem)**2 / (2*CJeff)
        return (h*fQubitHertz/Ec + 1)**2 / 8

    def _anharmonicity_hertz(self, C_g, C_J, C_r):
        elem = 1.60217663e-19
        h = 6.62607015e-34
        CJeff = self._eff_CJ(C_J, C_g, C_r)
        Ec = (elem)**2 / (2*CJeff)
        return Ec/h

    def get_free_params(self):
        raise NotImplementedError()

    def parse_params(self, param_constraints):
        default_params = self.get_free_params()
        x0 = []
        constrs = []
        mapped_params = {}
        for m, cur_param in enumerate(default_params):
            cur_param_constraints = param_constraints if cur_param in param_constraints else default_params
            #
            if isinstance(cur_param_constraints[cur_param], tuple) or isinstance(cur_param_constraints[cur_param], list) or isinstance(cur_param_constraints[cur_param], np.ndarray):
                cons = np.array(cur_param_constraints[cur_param])
                assert cons.size == 2, "Must provide the constraint as either a single value (equality) or a tuple (bounded region)."
                constrs.append((cons[0], cons[1]))
                x0.append(0.5*(cons[0]+cons[1]))
            else:
                constrs.append((cur_param_constraints[cur_param], cur_param_constraints[cur_param]))
                x0.append(cur_param_constraints[cur_param])
            mapped_params[cur_param] = m
        return x0, constrs, mapped_params
    
    def chk_constr_resp(self, constr_name, x, constrs, mps):
        constrs = constrs[mps[constr_name]]
        if isinstance(constrs, (list, tuple, np.ndarray)):
            leVal = x[mps[constr_name]]
            lo, hi = min(constrs), max(constrs)      # works for negative ranges too (chi, Delta)
            respected = lo - 1e-6 * abs(lo) <= leVal <= hi + 1e-6 * abs(hi)
        else:
            respected = np.abs(constrs / x[mps[constr_name]] - 1) < 1e-6
        if respected:
            return ""
        else:
            return f"[FAIL - should be {constrs}]"

class XmonDesigner(TransmonBase):
    def __init__(self, resonator):
        assert resonator.is_res_parallelLC(), "Resonator must be in a parallel-coupled arrangment."
        self.resonator = resonator
    
    def get_free_params(self):
        return {'fQubit':(1,20e9), 'C_g':(1e-18,1e-9), 'C_J':(1e-18,1e-9), 'chi':(-10e9,-1), 'Ej/Ec':(0.01,1000)}

    def optimise(self, param_constraints):
        x0, constrs, mps = self.parse_params(param_constraints)

        fres, Cres, Lres = self.resonator.get_res_frequency(), self.resonator.get_res_capacitance(), self.resonator.get_res_inductance()

        def func(x):
            return abs(self._chi_hertz(x[mps['C_g']], x[mps['C_J']], x[mps['fQubit']], fres, Cres, Lres) / x[mps['chi']] - 1) + abs(self.EJonEC(self._eff_CJ(x[mps['C_J']],x[mps['C_g']], Cres), x[mps['fQubit']]) / x[mps['Ej/Ec']] - 1)

        sol = scipy.optimize.minimize(func, x0, bounds=constrs, method='TNC', tol=1e-5)
        x = sol.x


        g = self._g_hertz(x[mps['C_g']], x[mps['C_J']], x[mps['fQubit']], Cres, Lres)
        chi = self._chi_hertz(x[mps['C_g']], x[mps['C_J']], x[mps['fQubit']], fres, Cres, Lres)
        anh = self._anharmonicity_hertz(sol.x[1], sol.x[2], Cres)

        x[mps['chi']] = chi
        x[mps['Ej/Ec']] = self.EJonEC(self._eff_CJ(x[mps['C_J']],x[mps['C_g']], Cres), x[mps['fQubit']])

        sigfigs = 5

        print(f"Cost Function Error: {func(x)/2*100}%")
        self.resonator.print()
        print("Qubit:")
        print(f"\tFrequency: {GenUtilities.add_units(sol.x[0],sigfigs)}Hz")
        print(f"\tAnharmonicity: {GenUtilities.add_units(anh,sigfigs)}Hz")
        print(f"\tg: {GenUtilities.add_units(g,sigfigs)}Hz")
        print(f"\tDelta: {GenUtilities.add_units(x[mps['fQubit']]-fres,sigfigs)}Hz")
        print(f"\tchi: {GenUtilities.add_units(chi,sigfigs)}Hz")
        print(f"\tCg: {GenUtilities.add_units(x[mps['C_g']],sigfigs)}F")
        print(f"\tCJ: {GenUtilities.add_units(x[mps['C_J']],sigfigs)}F")
        print(f"\tEj/Ec: {GenUtilities.add_units(x[mps['Ej/Ec']],sigfigs)}")

class FloatingTransmonDesigner(TransmonBase):
    def __init__(self, resonator):
        assert resonator.is_res_parallelLC(), "Resonator must be in a parallel-coupled arrangment."
        self.resonator = resonator
    """
    Symbol conventions
    C_g1 : Pad 1 to resonator
    C_g2 : Pad 2 to resonator
    C_q1 : Pad 1 to ground
    C_q2 : Pad 2 to ground
    C_J  : Pad mutual inductance + JJ capacitance 
    """

    def get_free_params(self):
        # new entries go at the end: optimise() indexes the first six by position (x[0], x[1:6])
        return {'fQubit':(1,20e9),
                'C_q1':(1e-18,1e-9), 'C_q2':(1e-18,1e-9),
                'C_g1':(1e-18,1e-9), 'C_g2':(1e-18,1e-9),
                'C_J':(1e-18,1e-9),
                'chi':(-10e9,-1), 'Ej/Ec':(0.01,1000),
                'C_sigma': (1e-18,1e-6),
                'beta': (0,1),
                'E_C': (1e3,50e9),          # Hz, E_C/h = e^2/(2 C_J,eff)/h (the E_C used for fQubit, Ej/Ec, g, chi)
                'Delta': (-20e9,20e9)}      # Hz, fQubit - fres

    def _eff_Cg(self, C_q1, C_q2, C_g1, C_g2):
        return (C_g1*C_q2 - C_g2*C_q1) / (C_q1 + C_q2 + C_g1 + C_g2)
    def _eff_Cq(self, C_q1, C_q2, C_g1, C_g2):
        return (C_g1*C_g2 + 2*C_g2*C_q1 + C_q1*C_q2) / (C_q1 + C_q2 + C_g1 + C_g2)
    def _Csigma(self, C_q1, C_q2, C_g1, C_g2, C_J):
        return (C_q1+C_g1)*(C_q2+C_g2) / (C_q1 + C_q2 + C_g1 + C_g2) + C_J
    def _beta(self, C_q1, C_q2, C_g1, C_g2, C_J):
        return (C_g1*C_q2 - C_g2*C_q1) / ((C_q1+C_g1)*(C_q2+C_g2) + (C_q1 + C_q2 + C_g1 + C_g2)*C_J)

    def _E_C_hertz(self, x, Cres):
        elem, h = 1.60217663e-19, 6.62607015e-34
        return elem**2 / (2 * self._eff_CJ(self._eff_Cq(*x[1:5]) + x[5], self._eff_Cg(*x[1:5]), Cres)) / h

    def optimise(self, param_constraints, print_results=True, kappa=None):
        """Finds capacitances and fQubit meeting param_constraints (a value fixes a parameter, a tuple bounds it).
        kappa (optional): the readout resonator's linewidth kappa/2pi in Hz (e.g. f_r / Q_ext), as this argument or
        as param_constraints['kappa']; adds the Purcell decay through the resonator,
        T1_purcell = Delta^2 / (2 pi kappa g^2), and 2|chi|/kappa to the results."""
        if kappa is None and 'kappa' in param_constraints:
            kappa = float(param_constraints['kappa'])
        x0, constrs, mps = self.parse_params(param_constraints)
        # capacitances whose range spans decades (e.g. the 1 aF - 1 nF defaults) start at typical values (clipped to
        # the range) rather than the range's midpoint (~0.5 nF, far from any real qubit). C_g1 != C_g2: a symmetric
        # start (C_g1 C_q2 = C_g2 C_q1) has no coupling, where chi is stuck at zero.
        typical = dict(C_q1=30e-15, C_q2=30e-15, C_g1=10e-15, C_g2=1e-15, C_J=30e-15)
        for name, value in typical.items():
            lo, hi = constrs[mps[name]]
            if lo > 0 and hi / lo > 100:
                x0[mps[name]] = min(max(value, lo), hi)

        fres, Cres, Lres = self.resonator.get_res_frequency(), self.resonator.get_res_capacitance(), self.resonator.get_res_inductance()

        def func(x):
            return abs(self._chi_hertz(self._eff_Cg(*x[1:5]), self._eff_Cq(*x[1:5])+x[5], x[0], fres, Cres, Lres) / x[mps['chi']] - 1) \
                    + abs(self.EJonEC(self._eff_CJ(self._eff_Cq(*x[1:5])+x[5], self._eff_Cg(*x[1:5]), Cres), x[mps['fQubit']]) / x[mps['Ej/Ec']] - 1) \
                    + abs(self._Csigma(*x[1:6]) / x[mps['C_sigma']] - 1) \
                    + abs(self._beta(*x[1:6]) / x[mps['beta']] - 1) \
                    + abs(self._E_C_hertz(x, Cres) / x[mps['E_C']] - 1) \
                    + abs((x[mps['fQubit']] - fres - x[mps['Delta']]) / fres)

        # a given Delta (value or range) is a constraint on fQubit = fres + Delta
        if 'Delta' in param_constraints:
            (flo, fhi), (dlo, dhi) = constrs[mps['fQubit']], constrs[mps['Delta']]
            flo, fhi = max(flo, fres + dlo), min(fhi, fres + dhi)
            assert flo <= fhi, f"Delta {param_constraints['Delta']} puts fQubit outside its range {constrs[mps['fQubit']]}."
            constrs[mps['fQubit']] = (flo, fhi)
            x0[mps['fQubit']] = 0.5 * (flo + fhi)
            x0[mps['Delta']] = x0[mps['fQubit']] - fres
        # start values of E_C and Delta, if not given, follow the start geometry
        if 'E_C' not in param_constraints:
            x0[mps['E_C']] = self._E_C_hertz(x0, Cres)
        if 'Delta' not in param_constraints:
            x0[mps['Delta']] = x0[mps['fQubit']] - fres
        x0[mps['C_sigma']] = self._Csigma(*x0[1:6])
        x0[mps['beta']] = self._beta(*x0[1:6])
        # optimise in normalised variables (x / scale): the parameters span ~1e-15 F to ~1e9 Hz, and Nelder-Mead's
        # simplex steps are relative to the start values. Restarted from the result until the cost stops improving.
        x0 = np.array(x0, dtype=float)
        scale = np.array([abs(v) if v != 0 else max(abs(lo), abs(hi), 1.0) for v, (lo, hi) in zip(x0, constrs)])
        zbounds = [(lo / s, hi / s) for (lo, hi), s in zip(constrs, scale)]
        z, best = x0 / scale, np.inf
        for _ in range(10):
            sol = scipy.optimize.minimize(lambda z: func(z * scale), z, bounds=zbounds, method='Nelder-Mead',
                                        options=dict(maxiter=20000, maxfev=20000, xatol=1e-12, fatol=1e-14, adaptive=True))
            z = sol.x
            if sol.fun > best * (1 - 1e-6):
                break
            best = sol.fun
        sol.x = z * scale
        cost_err = func(sol.x)/2*100      # before the derived entries of x are overwritten below
        x = sol.x.copy()

        g = self._g_hertz(self._eff_Cg(*sol.x[1:5]), self._eff_Cq(*sol.x[1:5])+sol.x[5], sol.x[0], Cres, Lres)
        chi = self._chi_hertz(self._eff_Cg(*sol.x[1:5]), self._eff_Cq(*sol.x[1:5])+sol.x[5], sol.x[0], fres, Cres, Lres)
        anh = self._anharmonicity_hertz(self._eff_Cg(*sol.x[1:5]), self._eff_Cq(*sol.x[1:5])+sol.x[5], Cres)

        x[mps['beta']] = self._beta(*x[1:6])
        x[mps['C_sigma']] = self._Csigma(*x[1:6])
        x[mps['Ej/Ec']] = self.EJonEC(self._eff_CJ(self._eff_Cq(*x[1:5])+x[5], self._eff_Cg(*x[1:5]), Cres), x[mps['fQubit']])
        x[mps['E_C']] = self._E_C_hertz(x, Cres)
        x[mps['Delta']] = x[mps['fQubit']] - fres

        # Josephson energy and inductance, from the same effective capacitances as g, chi and Ej/Ec
        h, elem = 6.62607015e-34, 1.60217663e-19
        C_J_eff_total = self._eff_Cq(*x[1:5]) + x[mps['C_J']]
        E_J = self._EJ_from_QubitFreqHertz(x[mps['fQubit']], C_J_eff_total, self._eff_Cg(*x[1:5]), Cres)   # J
        Phi0 = h / (2 * elem)
        L_J = (Phi0 / (2 * np.pi))**2 / E_J                                                              # H

        # Purcell decay through the readout resonator (single mode, dispersive limit): gamma = kappa (g/Delta)^2 with
        # kappa the angular linewidth, i.e. 2 pi x (the linewidth in Hz given here)
        if kappa is not None:
            gamma_purcell = 2 * np.pi * kappa * (g / x[mps['Delta']])**2                                   # 1/s
            T1_purcell = 1 / gamma_purcell                                                                # s

        sigfigs = 5
        if print_results:
            print(f"Cost Function Error: {cost_err}%")
            self.resonator.print()
            print("Qubit:")
            print(f"\tFrequency: {GenUtilities.add_units(sol.x[0],sigfigs)}Hz" + self.chk_constr_resp('fQubit', x,constrs,mps))
            print(f"\tAnharmonicity: {GenUtilities.add_units(anh,sigfigs)}Hz")
            print(f"\tg: {GenUtilities.add_units(g,sigfigs)}Hz")
            print(f"\tDelta: {GenUtilities.add_units(x[mps['Delta']],sigfigs)}Hz" + self.chk_constr_resp('Delta', x,constrs,mps))
            print(f"\tchi: {GenUtilities.add_units(chi,sigfigs)}Hz" + self.chk_constr_resp('chi', x,constrs,mps))
            print(f"\tCq1: {GenUtilities.add_units(x[mps['C_q1']],sigfigs)}F" + self.chk_constr_resp('C_q1', x,constrs,mps))
            print(f"\tCq2: {GenUtilities.add_units(x[mps['C_q2']],sigfigs)}F" + self.chk_constr_resp('C_q2', x,constrs,mps))
            print(f"\tCg1: {GenUtilities.add_units(x[mps['C_g1']],sigfigs)}F" + self.chk_constr_resp('C_g1', x,constrs,mps))
            print(f"\tCg2: {GenUtilities.add_units(x[mps['C_g2']],sigfigs)}F" + self.chk_constr_resp('C_g2', x,constrs,mps))
            print(f"\tCJ: {GenUtilities.add_units(x[mps['C_J']],sigfigs)}F" + self.chk_constr_resp('C_J', x,constrs,mps))
            print(f"\tEC: {GenUtilities.add_units(x[mps['E_C']],sigfigs)}Hz" + self.chk_constr_resp('E_C', x,constrs,mps))
            print(f"\tEJ: {GenUtilities.add_units(E_J / h, sigfigs)}Hz")
            print(f"\tLJ: {GenUtilities.add_units(L_J, sigfigs)}H")
            if kappa is not None:
                print(f"\tkappa/2π: {GenUtilities.add_units(kappa, sigfigs)}Hz")
                print(f"\tT1 (Purcell): {GenUtilities.add_units(T1_purcell, sigfigs)}s")
                print(f"\t2|chi|/kappa: {GenUtilities.add_units(2 * abs(chi) / kappa, sigfigs, True)}")
            print(f"\tEj/Ec: {GenUtilities.add_units(x[mps['Ej/Ec']],sigfigs, True)}" + self.chk_constr_resp('Ej/Ec', x,constrs,mps))
            print(f"\tCΣ: {GenUtilities.add_units(x[mps['C_sigma']],sigfigs)}F" + self.chk_constr_resp('C_sigma', x,constrs,mps))
            print(f"\tbeta: {GenUtilities.add_units(x[mps['beta']],sigfigs, True)}" + self.chk_constr_resp('beta', x,constrs,mps))

        results = {
            "cost_error_%": cost_err,
            "fQubit_Hz": x[mps["fQubit"]],
            "anh_Hz": anh,
            "g_Hz": g,
            "Delta_Hz": x[mps["Delta"]],
            "chi_Hz": chi,
            "C_q1_F": x[mps["C_q1"]],
            "C_q2_F": x[mps["C_q2"]],
            "C_g1_F": x[mps["C_g1"]],
            "C_g2_F": x[mps["C_g2"]],
            "C_J_F": x[mps["C_J"]],
            "E_C_Hz": x[mps["E_C"]],
            "E_J_Hz": E_J / h,
            "L_J_H": L_J,
            "Ej_Ec_ratio": x[mps["Ej/Ec"]],
            "C_sigma_F": x[mps["C_sigma"]],
            "beta": x[mps["beta"]],
        }
        if kappa is not None:
            results.update({"kappa_Hz": kappa, "T1_purcell_s": T1_purcell, "gamma_purcell_per_s": gamma_purcell,
                            "chi_over_kappa_2": 2 * abs(chi) / kappa})
        # return results as dictionary
        return results

class JosephsonJunctionDesigner:
    '''
    Design and characterisation of Josephson junctions: single junctions or SQUIDs (junctions in parallel).

    Junction geometries are given as ``(w_bottom, w_top)`` in metres: the widths of the bottom and top
    electrodes where they overlap. Pass one tuple for a single junction or a list of tuples for a SQUID.
    The sidewall contribution models the top electrode climbing the sidewalls of the bottom electrode,
    giving an effective area ``w_top*(w_bottom + n_sidewalls*t_bottom)``.

    Uses the Ambegaokar-Baratoff relation ``Ic*Rn = pi*Delta/(2e)`` (T=0) with the BCS gap
    ``Delta = 1.764*kB*Tc``, and the transmon approximation ``f01 = sqrt(8*EJ*EC) - EC``.
    All quantities are SI (m, m^2, A/m^2, Ohm, H); the energies EJ and EC are in Hertz (i.e. E/h).

    Inputs:
        - Tc          Superconducting critical temperature in Kelvin (default 1.2 K for thin-film Al).
        - R_ratio     Ratio of normal-state resistance at cryogenic temperatures to that at room
                      temperature, Rn/R_RT. Typically ~1.1-1.2 for AlOx junctions (default 1.0).
        - t_bottom    Thickness of the bottom electrode in metres (used for the sidewall contribution).
        - n_sidewalls Number of bottom-electrode sidewalls contacted by the top electrode
                      (2 for a Manhattan/cross-type junction).
    '''
    def __init__(self, Tc=1.2, R_ratio=1.0, t_bottom=0.0, n_sidewalls=2):
        self._IcRn = np.pi * 1.764*scipy.constants.k*Tc / (2*scipy.constants.e)
        self._R_ratio = R_ratio
        self._t_bottom = t_bottom
        self._n_sidewalls = n_sidewalls

    def _areas(self, junctions, sidewalls):
        jjs = np.atleast_2d(np.asarray(junctions, dtype=float))
        assert jjs.shape[1] == 2, "Supply junctions as (w_bottom, w_top) or a list of such tuples for a SQUID."
        return jjs[:,1] * (jjs[:,0] + sidewalls*self._n_sidewalls*self._t_bottom)

    #####Geometry#####
    def get_area(self, junctions, sidewalls=True):
        '''Total effective junction area in m^2 (summed over all junctions for a SQUID).'''
        return np.sum(self._areas(junctions, sidewalls))

    def get_asymmetry(self, junctions, sidewalls=True):
        '''SQUID asymmetry d = (A1-A2)/(A1+A2) = (EJ1-EJ2)/(EJ1+EJ2), assuming uniform Jc.'''
        A = self._areas(junctions, sidewalls)
        assert A.size == 2, "Asymmetry is only defined for a two-junction SQUID."
        return (A[0]-A[1]) / (A[0]+A[1])

    def get_required_area(self, EJ, Jc):
        '''Total effective junction area (m^2) required to reach EJ (Hz; EJ_sum for a SQUID) for a given Jc (A/m^2).'''
        return self.get_Ic_from_EJ(EJ) / Jc

    #####Resistance <-> Jc#####
    def get_Jc(self, R_RT, junctions, sidewalls=True):
        '''Critical current density (A/m^2) from the measured room-temperature resistance (total, for a SQUID).'''
        return self._IcRn / (R_RT*self._R_ratio) / self.get_area(junctions, sidewalls)

    def get_R_RT(self, Jc, junctions, sidewalls=True):
        '''Expected room-temperature resistance (Ohm) for junction(s) of given size and Jc (A/m^2).'''
        return self._IcRn / (Jc * self.get_area(junctions, sidewalls)) / self._R_ratio

    def get_RA(self, R_RT, junctions, sidewalls=True):
        '''Specific (room-temperature) resistance R_RT*A in Ohm.m^2 - a process constant independent of size.'''
        return R_RT * self.get_area(junctions, sidewalls)

    #####Energies#####
    def get_EC(self, C):
        '''Charging energy EC = e^2/(2C) in Hz for a total capacitance C (F).'''
        return scipy.constants.e**2 / (2*C*scipy.constants.h)

    def get_EJ(self, fQubit, EC, flux=0.0, d=0.0):
        '''
        EJ (Hz) from the measured qubit frequency fQubit (Hz) and EC (Hz).
        For a SQUID measured at flux bias ``flux`` (in units of Phi0) with asymmetry d,
        returns the zero-flux EJ_sum = EJ1 + EJ2 (i.e. that set by the total junction area).
        '''
        return (fQubit + EC)**2 / (8*EC) / self.get_flux_factor(flux, d)

    def get_flux_factor(self, flux, d=0.0):
        '''SQUID tuning factor EJ(flux)/EJ_sum = |cos(pi*flux)|*sqrt(1 + d^2*tan^2(pi*flux)); flux in Phi0.'''
        return np.sqrt(np.cos(np.pi*flux)**2 + d**2*np.sin(np.pi*flux)**2)

    def get_qubit_freq(self, EJ, EC, flux=0.0, d=0.0):
        '''Transmon qubit frequency (Hz) from EJ (Hz; EJ_sum for a SQUID) and EC (Hz) at flux bias ``flux`` (Phi0).'''
        return np.sqrt(8*EJ*self.get_flux_factor(flux, d)*EC) - EC

    def get_EJ_from_R_RT(self, R_RT):
        '''EJ (Hz) from the room-temperature resistance (total, for a SQUID) via Ambegaokar-Baratoff.'''
        return self.get_EJ_from_Ic(self._IcRn / (R_RT*self._R_ratio))

    def get_R_RT_from_EJ(self, EJ):
        '''Target room-temperature resistance (Ohm) to achieve a given EJ (Hz; EJ_sum for a SQUID).'''
        return self._IcRn / self.get_Ic_from_EJ(EJ) / self._R_ratio

    #####Ic, EJ, LJ conversions#####
    def get_EJ_from_Ic(self, Ic):
        '''EJ = hbar*Ic/(2e) in Hz.'''
        return Ic / (4*np.pi*scipy.constants.e)

    def get_Ic_from_EJ(self, EJ):
        '''Critical current (A) from EJ (Hz).'''
        return EJ * 4*np.pi*scipy.constants.e

    def get_LJ(self, EJ):
        '''Josephson inductance LJ = Phi0/(2*pi*Ic) in Henry from EJ (Hz).'''
        return scipy.constants.hbar / (2*scipy.constants.e * self.get_Ic_from_EJ(EJ))

    def characterise(self, R_RT, junctions, EC=None, print_results=True):
        '''
        Summarise a measured junction/SQUID from its room-temperature resistance and geometry.
        If EC (Hz) is given, also predicts the (zero-flux) qubit frequency. Returns a dictionary of results.
        '''
        EJ = self.get_EJ_from_R_RT(R_RT)
        results = {
            "R_RT_Ohm": R_RT,
            "Rn_Ohm": R_RT*self._R_ratio,
            "Ic_A": self.get_Ic_from_EJ(EJ),
            "area_m2": self.get_area(junctions, False),
            "area_sidewalls_m2": self.get_area(junctions, True),
            "Jc_A_m2": self.get_Jc(R_RT, junctions, False),
            "Jc_sidewalls_A_m2": self.get_Jc(R_RT, junctions, True),
            "EJ_Hz": EJ,
            "LJ_H": self.get_LJ(EJ),
        }
        if len(self._areas(junctions, True)) == 2:
            results["asymmetry"] = self.get_asymmetry(junctions, True)
        if EC is not None:
            results.update({"EC_Hz": EC, "EJ_EC_ratio": EJ/EC, "fQubit_Hz": self.get_qubit_freq(EJ, EC)})
        if print_results:
            fmt = {"R_RT_Ohm": ("R_RT", "Ω"), "Rn_Ohm": ("Rn", "Ω"), "Ic_A": ("Ic", "A"),
                   "area_m2": ("Area", "μm²", 1e12), "area_sidewalls_m2": ("Area (sidewalls)", "μm²", 1e12),
                   "Jc_A_m2": ("Jc", "μA/μm²", 1e-6), "Jc_sidewalls_A_m2": ("Jc (sidewalls)", "μA/μm²", 1e-6),
                   "EJ_Hz": ("EJ", "Hz"), "LJ_H": ("LJ", "H"), "asymmetry": ("Asymmetry d", ""),
                   "EC_Hz": ("EC", "Hz"), "EJ_EC_ratio": ("EJ/EC", ""), "fQubit_Hz": ("fQubit", "Hz")}
            print("Josephson Junction:")
            for k, v in results.items():
                name, unit, *scale = fmt[k]
                val = f"{v*scale[0]:.5g} " if scale else GenUtilities.add_units(float(v), 5, unit == '')
                print(f"\t{name}: {val}{unit}")
        return results

if __name__ == '__main__':
    XmonDesigner(ResonatorHalfWave(10.5e9)).optimise({
    'fQubit':5.5e9,
    'C_g':8.1e-15,#(0.1e-15,8.1e-15),
    'C_J':22e-15,
    'chi':(-10e6,-0.0e6),
    'Ej/Ec':(1,100)})
    FloatingTransmonDesigner(ResonatorHalfWave(7.5e9)).optimise({'fQubit':(1e9, 10e9), 
                                                                  'C_q1':(30.862e-15),
                                                                  'C_q2':(31.974e-15),
                                                                  'C_g1':(10.910e-15),
                                                                  'C_g2':(0.916e-15),
                                                                  'C_J':(42.461e-15, 55e-15),
                                                                  'chi':(-0.9e6,-0.2e6),
                                                                  'Ej/Ec':20})

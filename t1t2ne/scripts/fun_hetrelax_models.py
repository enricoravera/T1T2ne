#! /usr/bin/env python3

import numpy as np
import klassez as kz
import scipy.constants


def d(r=1.02e-10, nuc1='1H', nuc2='15N'):
    r"""
    Dipole-dipole coupling constant d.

    .. math::

        d = \frac{\mu_0 h \gamma_1 \gamma_2}{16 \pi^2 r^3}

    .. note::
        This is **half** of the constant :math:`d` defined by `Fushman`_ (which has :math:`8\pi^2`
        in the denominator). The relaxation equations in this module are written accordingly,
        e.g. :math:`R_1` contains :math:`d^2 \left[J(\omega_H - \omega_X) + 6J(\omega_H + \omega_X)\right]`
        instead of :math:`\frac{d_F^2}{4}[\ldots]`.

    .. _Fushman: https://pmc.ncbi.nlm.nih.gov/articles/PMC4361738/

    Parameters
    ----------
    r : float
        Distance between the two nuclei in meters (default is 1.02e-10 m, typical for an NH bond).
    nuc1 : str
        First nucleus (default is '1H').
    nuc2 : str
        Second nucleus (default is '15N').

    Returns
    -------
    d_val : float
        Dipole-dipole coupling constant in rad/s. It is signed: it carries the sign of
        :math:`\gamma_1 \gamma_2`, i.e. it is negative for 1H-15N.
    """
    gamma1 = kz.sim.gamma[nuc1] * 2 * np.pi * 1e6
    gamma2 = kz.sim.gamma[nuc2] * 2 * np.pi * 1e6
    d_val = scipy.constants.mu_0 * scipy.constants.h * gamma1 * gamma2 / (r)**3 / (16 * np.pi**2)
    return d_val


def c(Deltasigma=-160, nuc='15N'):
    r"""
    CSA constant c, per unit magnetic field.

    .. math::

        c = -\frac{\Delta \sigma \gamma}{3}

    The CSA interaction strength is :math:`c B_0` (rad/s). With this definition
    :math:`c^2 B_0^2 = c_F^2/3`, where :math:`c_F = \Delta\sigma\gamma B_0/\sqrt{3}` is the constant
    used by `Fushman`_.

    .. _Fushman: https://pmc.ncbi.nlm.nih.gov/articles/PMC4361738/

    Parameters
    ----------
    Deltasigma : float
        CSA (anisotropy of the axially symmetric shielding tensor) in ppm (default is -160).
    nuc : str
        Nucleus (default is '15N').

    Returns
    -------
    c_val : float
        CSA constant in rad T^-1 s^-1. It is signed: it carries the sign of
        :math:`\Delta\sigma\gamma` (the product :math:`d \cdot c` is what determines the sign of the
        cross-correlated rates).
    """
    gamma = kz.sim.gamma[nuc] * 2 * np.pi * 1e6  # in rad T^-1 s^-1
    ds = Deltasigma * 1e-6  # dimensionless
    c_val = -(ds * gamma) / 3  # in rad T^-1 s^-1
    return c_val


def omega(B, nuc='1H'):
    """
    Larmor frequency of a nucleus.

    Parameters
    ----------
    B : float
        Magnetic field strength in Tesla.
    nuc : str, optional
        Nucleus (default is '1H').

    Returns
    -------
    w : float
        Larmor frequency in rad/s (signed, as :math:`\\gamma` is).
    """
    gamma = kz.sim.gamma[nuc] * 2 * np.pi * 1e6
    w = gamma * B
    return w


def J_omega_tau_iso(w, tau):
    r"""
    Spectral density for isotropic tumbling, **including the 2/5 prefactor**.

    .. math::

        J(\omega) = \frac{2}{5} \frac{\tau}{1 + \omega^2 \tau^2}

    Every relaxation expression in this module assumes this normalization.

    Parameters
    ----------
    w : float
        Frequency in rad/s.
    tau : float
        Correlation time in seconds.

    Returns
    -------
    J : float
        Spectral density in seconds.
    """
    J = (2 / 5) * (tau / (1 + (w * tau)**2))
    return J


def J_omega_tau_aniso(w, D_comp, r_pdb):
    r"""
    Spectral density for fully anisotropic rotational diffusion (Woessner), **including the 2/5 prefactor**:

    .. math::

        J(\omega) = \frac{2}{5} \sum_{j=1}^{5} A_j \frac{\tau_j}{1 + \omega^2 \tau_j^2},
        \qquad \tau_j^{-1} = D_j

    with the five effective rates

    .. math::

        D_1 = 4D_{xx} + D_{yy} + D_{zz}, \; D_2 = D_{xx} + 4D_{yy} + D_{zz}, \; D_3 = D_{xx} + D_{yy} + 4D_{zz}, \;
        D_{4,5} = 6(D_{iso} \pm \Delta), \quad \Delta = \sqrt{D_{iso}^2 - L^2}

    where :math:`D_{xx}, D_{yy}, D_{zz}` are the principal values of the diffusion tensor,
    :math:`D_{iso}` is their mean and :math:`L^2 = (D_{xx}D_{yy} + D_{xx}D_{zz} + D_{yy}D_{zz})/3`.
    The amplitudes :math:`A_j` depend on the components :math:`r_x, r_y, r_z` of the bond versor in the
    principal axis frame of the tensor. For an axially symmetric tensor :math:`\Delta = 0`; this limit is
    handled explicitly (the :math:`D_4`, :math:`D_5` terms then merge).

    Parameters
    ----------
    w : float
        Frequency in rad/s.
    D_comp : array_like
        Components of the diffusion tensor in the PDB frame (Dxx, Dyy, Dzz, Dxy, Dxz, Dyz), in s^-1.
    r_pdb : array_like
        Vector along the NH bond in the PDB frame (it does not need to be normalized; it is not modified).

    Returns
    -------
    J : float
        Anisotropic spectral density in seconds.
    """
    r_pdb = np.asarray(r_pdb, dtype=float)
    r_pdb = r_pdb / np.linalg.norm(r_pdb)  # not in place: do not modify the caller's array
    D_mat = np.array([[D_comp[0], D_comp[3], D_comp[4]],
                      [D_comp[3], D_comp[1], D_comp[5]],
                      [D_comp[4], D_comp[5], D_comp[2]]])
    Deig, R = np.linalg.eigh(D_mat)  # symmetric matrix: real eigenvalues and orthonormal eigenvectors
    r = R.T @ r_pdb
    Diso = np.sum(Deig) / 3
    Dq = (Deig[0] * Deig[1] + Deig[0] * Deig[2] + Deig[1] * Deig[2]) / 3
    Delta = np.sqrt(max(Diso**2 - Dq, 0.0))
    Dd = 6 * Delta
    D = np.zeros(5)
    A = np.zeros(5)
    D[0] = 4 * Deig[0] + Deig[1] + Deig[2]
    D[1] = 4 * Deig[1] + Deig[0] + Deig[2]
    D[2] = 4 * Deig[2] + Deig[0] + Deig[1]
    D[3] = 6 * Diso + Dd
    D[4] = 6 * Diso - Dd
    A[0] = 3 * r[1]**2 * r[2]**2
    A[1] = 3 * r[0]**2 * r[2]**2
    A[2] = 3 * r[0]**2 * r[1]**2

    if Delta > 1e-12 * Diso:
        # delta_i = (D_i - D_iso)/Delta, with D_i the principal values of the tensor
        dl = (Deig - Diso) / Delta
    else:
        # axially symmetric limit: D4 = D5, so the +/- term cancels in the sum
        dl = np.zeros(3)

    base = (1 / 4) * (3 * np.sum(r**4) - 1)
    corr = (1 / 12) * (dl[0] * (3 * r[0]**4 + 6 * r[1]**2 * r[2]**2 - 1)
                       + dl[1] * (3 * r[1]**4 + 6 * r[0]**2 * r[2]**2 - 1)
                       + dl[2] * (3 * r[2]**4 + 6 * r[0]**2 * r[1]**2 - 1))
    A[3] = base - corr
    A[4] = base + corr

    Dlor = D / (D**2 + w**2)
    J = (2 / 5) * np.sum(A * Dlor)
    return J


def LS_iso(w, S2s, taus):
    r"""
    Isotropic Lipari-Szabo extended model-free spectral density (parallel sum of Lorentzians, with
    the 2/5 prefactor included in :func:`J_omega_tau_iso`).

    .. math::

        J(\omega) = \sum_{i=0}^{n} w_i J(\omega, \tau_i), \qquad
        w_i = S^2_i \prod_{j<i} (1 - S^2_j) \; (i < n), \qquad w_n = \prod_{j<n} (1 - S^2_j)

    The correlation times must be sorted from the **slowest** (:math:`\tau_0`, usually the global
    tumbling) to the **fastest** (:math:`\tau_n`). :math:`S^2_i` is the fraction of the correlation
    function that decays with :math:`\tau_i`, i.e. the order parameter of all the motions faster
    than :math:`\tau_i`. The last correlation time receives the remainder :math:`w_n`, so
    ``S2s`` must contain one element less than ``taus``. The weights sum to 1.

    Example: ``S2s=[0.9], taus=[1e-9, 1e-11]`` gives :math:`0.9 J(\tau=1\,\mathrm{ns}) + 0.1 J(\tau=10\,\mathrm{ps})`.

    Parameters
    ----------
    w : float
        Frequency in rad/s.
    S2s : float or list of floats
        Order parameters. Length: ``len(taus) - 1``.
    taus : list of floats
        Correlation times in seconds, from the slowest to the fastest.

    Returns
    -------
    LS : float
        Lipari-Szabo spectral density.
    """
    if isinstance(S2s, (float, int)):
        S2s = [S2s]
    if len(S2s) != len(taus) - 1:
        raise ValueError("S2s must be one less than the taus ")
    weights = np.zeros(len(taus))
    prod = 1.0
    for i, s in enumerate(S2s):
        weights[i] = s * prod
        prod *= (1 - s)
    weights[-1] = prod
    LS = 0
    for i in range(len(taus)):
        LS += weights[i] * J_omega_tau_iso(w, taus[i])
    return LS


def LS_aniso(w, S2s, taus, D_comp, r_pdb):
    r"""
    Anisotropic Lipari-Szabo extended model-free spectral density. Same weighting scheme as :func:`LS_iso`,
    but the slowest term is the global anisotropic tumbling (:func:`J_omega_tau_aniso`) instead of an
    isotropic Lorentzian:

    .. math::

        J(\omega) = w_0 J_{aniso}(\omega) + \sum_{i=1}^{n} w_i J(\omega, \tau_{i-1}), \qquad
        w_i = S^2_i \prod_{j<i} (1 - S^2_j) \; (i < n), \qquad w_n = \prod_{j<n} (1 - S^2_j)

    Parameters
    ----------
    w : float
        Frequency in rad/s.
    S2s : float or list of floats
        Order parameters: ``S2s[0]`` is the weight of the anisotropic global tumbling, ``S2s[i]`` that of ``taus[i-1]``.
        Length: ``len(taus)``. The last correlation time, ``taus[-1]``, receives the remainder.
    taus : list of floats
        Correlation times in seconds of the internal motions, from the slowest to the fastest.
    D_comp : array_like
        Diffusion tensor components (Dxx, Dyy, Dzz, Dxy, Dxz, Dyz) in the PDB frame.
    r_pdb : array_like
        NH bond vector in the PDB frame.

    Returns
    -------
    LS : float
        Lipari-Szabo spectral density.
    """
    if isinstance(S2s, (float, int)):
        S2s = [S2s]
    if len(S2s) != len(taus):
        raise ValueError("S2s must be as long as taus ")
    weights = np.zeros(len(taus) + 1)
    prod = 1.0
    for i, s in enumerate(S2s):
        weights[i] = s * prod
        prod *= (1 - s)
    weights[-1] = prod
    LS = weights[0] * J_omega_tau_aniso(w, D_comp, r_pdb)
    for i in range(len(taus)):
        LS += weights[i + 1] * J_omega_tau_iso(w, taus[i])
    return LS


def J_Freed(w, d, D_target, D_cosolute, tau_1=1e-9, tau_2=None):
    r"""
    Freed spectral density function for outer sphere relaxation. Equations 6.42, 6.48 and 6.50 in `Bertini et al. 2016`_.

    .. _Bertini et al. 2016: https://www.sciencedirect.com/science/chapter/monograph/pii/B9780444634368000065

    .. math::

        \tau_D &= \frac{d^2}{D_{target} + D_{cosolute}} \\
        z &= \sqrt{2 \left(|\omega| \tau_D + \frac{\tau_D}{\tau_1}\right)} \\
        J(\omega) &= \frac{2}{5} \frac{1 + \frac{5 z}{8} + \frac{z^2}{8}}{1 + z + \frac{z^2}{2} + \frac{z^3}{6} + \frac{4 z^4}{81} + \frac{z^5}{81} + \frac{z^6}{648}}

    .. note::
        The previous docstring had :math:`z = \sqrt{2|\omega|\tau_D + \tau_D/\tau_1}`, which differs from the
        code (the factor 2 multiplies both terms). The docstring now matches the code; check which one is
        the intended eq. 6.50.

    Parameters
    ----------
    w : float
        Frequency in rad/s.
    d : float
        Distance of closest approach of the paramagnetic center and the nucleus in meters.
    D_target : float
        Diffusion coefficient of the target molecule in m^2/s.
    D_cosolute : float
        Diffusion coefficient of the cosolute in m^2/s.
    tau_1 : float
        Longitudinal correlation time of the electron in seconds.
    tau_2 : float or None
        Transverse correlation time of the electron in seconds (default None, set to tau_1).
        Currently **not used** in the calculation.

    Returns
    -------
    J : float
        Spectral density.
    """

    tau_D = d**2 / (D_target + D_cosolute)  # equation 6.42
    if tau_2 is None:
        tau_2 = tau_1
    z = np.sqrt(2 * (np.abs(w) * tau_D + tau_D / tau_1))  # equation 6.50

    J = (2 / 5) * (1 + 5 * z / 8 + z**2 / 8) / (1 + z + z**2 / 2 + z**3 / 6 + 4 * z**4 / 81 + z**5 / 81 + z**6 / 648)  # equation 6.48

    return J


def J(J_func, w, f_args):
    """
    General function to calculate the spectral density J using a given J_func. Supports:

    - Isotropic Lipari-Szabo: ``J_func = LS_iso``, ``f_args = (S2s, taus)``
    - Anisotropic Lipari-Szabo: ``J_func = LS_aniso``, ``f_args = (S2s, taus, D_comp, r_pdb)``
    - Freed outer sphere: ``J_func = J_Freed``, ``f_args = (d, D_target, D_cosolute, tau_1, tau_2)``

    Parameters
    ----------
    J_func : function
        Spectral density function to use (:func:`LS_iso`, :func:`LS_aniso` or :func:`J_Freed`).
    w : float
        Frequency in rad/s.
    f_args : list, tuple or dict
        Arguments for J_func, after ``w``.

    Returns
    -------
    J : float
        Spectral density.
    """
    if isinstance(f_args, dict):
        return J_func(w, **f_args)

    return J_func(w, *f_args)


# H-X relaxation terms R1, R2, NOE. everything defaults to NH.
def R1R2nOe(B, r=1.02e-10, nuc1='1H', nuc2='15N', Deltasigma=-160, func=LS_iso, f_args=([0.9], [1e-9, 1e-11]), Rex=0):
    r"""
    H-X auto-relaxation rates R1, R2 and steady-state heteronuclear NOE, following `Fushman`_, written with
    the constants :math:`d` (:func:`d`) and :math:`c` (:func:`c`) of this module (:math:`d = d_F/2`,
    :math:`c^2B^2 = c_F^2/3`) and with spectral densities that include the 2/5 factor:

    .. _Fushman: https://pmc.ncbi.nlm.nih.gov/articles/PMC4361738/

    .. math:: R_1 = d^2 \left[J(\omega_H - \omega_X) + 6 J(\omega_H + \omega_X)\right] + 3 (c^2 B^2 + d^2) J(\omega_X)

    .. math:: R_2 = R_{ex} + \frac{1}{2} d^2 \left[J(\omega_H - \omega_X) + 6 J(\omega_H + \omega_X) + 6 J(\omega_H)\right] + \frac{1}{2} (c^2 B^2 + d^2) \left[4 J(0) + 3 J(\omega_X)\right]

    .. math:: \mathrm{NOE} = 1 + \frac{d^2}{R_1} \frac{\gamma_H}{\gamma_X} \left[6 J(\omega_H + \omega_X) - J(\omega_H - \omega_X)\right]

    Parameters
    ----------
    B : float
        Magnetic field strength in Tesla.
    r : float
        Distance between the nuclei in meters (default is 1.02e-10 m, typical for an NH bond).
    nuc1 : str
        First nucleus (default is '1H').
    nuc2 : str
        Second nucleus (default is '15N').
    Deltasigma : float
        CSA of nuc2 in ppm (default is -160).
    func : function
        Function to calculate the spectral density (default is :func:`LS_iso`).
    f_args : list
        Arguments for the spectral density function, after ``w`` (default is ``([0.9], [1e-9, 1e-11])``).
    Rex : float
        Optional exchange contribution to R2 in s^-1 (default is 0).

    Returns
    -------
    R1 : float
        Longitudinal relaxation rate in s^-1.
    R2 : float
        Transverse relaxation rate in s^-1.
    nOe : float
        Steady-state heteronuclear NOE (dimensionless): the ratio of the intensities with and without
        saturation of nuc1.
    """
    d_val = d(r=r, nuc1=nuc1, nuc2=nuc2)
    c_val = c(Deltasigma=Deltasigma, nuc=nuc2)
    gamma1overgamma2 = kz.sim.gamma[nuc1] / kz.sim.gamma[nuc2]
    J_0 = J(func, 0, f_args)
    J_nuc1 = J(func, omega(B, nuc1), f_args)
    J_nuc2 = J(func, omega(B, nuc2), f_args)
    J_sum = J(func, abs(omega(B, nuc1) + omega(B, nuc2)), f_args)
    J_diff = J(func, abs(omega(B, nuc1) - omega(B, nuc2)), f_args)
    R1 = (d_val**2 * (J_diff + 6 * J_sum)) + 3 * (c_val**2 * B**2 + d_val**2) * J_nuc2
    R2 = Rex + 0.5 * d_val**2 * (J_diff + 6 * J_sum + 6 * J_nuc1) + 0.5 * (c_val**2 * B**2 + d_val**2) * (4 * J_0 + 3 * J_nuc2)
    nOe = 1 + (d_val**2 / R1) * gamma1overgamma2 * (6 * J_sum - J_diff)
    return R1, R2, nOe


def eta_z_eta_xy(B, r=1.02e-10, nuc1='1H', nuc2='15N', Deltasigma=-160, theta=17 * np.pi / 180, func=LS_iso, f_args=([0.9], [1e-9, 1e-11])):
    r"""
    Cross-correlated relaxation rates between the dipolar and the CSA interactions, :math:`\eta_z`
    (longitudinal) and :math:`\eta_{xy}` (transverse), assuming an axially symmetric CSA tensor of nuc2
    whose unique axis makes an angle :math:`\theta` with the nuc1-nuc2 bond. The expressions follow `Salvi`_
    and `Goldman`_, written with the constants :math:`d` and :math:`c` of this module and spectral densities
    that include the 2/5 factor:

    .. _Salvi: https://www.sciencedirect.com/science/article/pii/S0079656517300213

    .. math:: \eta_z = P_2(\cos\theta) \, d \, c \, B_0 \, 6 J(\omega_X)

    .. _Goldman: https://doi.org/10.1016/0022-2364(84)90055-6

    .. math:: \eta_{xy} = P_2(\cos\theta) \, d \, c \, B_0 \left[4 J(0) + 3 J(\omega_X)\right]

    with :math:`P_2(x) = (3x^2 - 1)/2`. These are twice the geometric mean of the corresponding dipolar and
    CSA auto-relaxation terms of :func:`R1R2nOe` (when :math:`\theta = 0`), so that no additional 1/2 factor is
    needed with the :math:`d` defined in this module. The TROSY and anti-TROSY transverse rates are
    :math:`R_2 \mp \eta_{xy}`, hence :math:`R_{anti-TROSY} - R_{TROSY} = 2 \eta_{xy}`.

    Parameters
    ----------
    B : float
        Magnetic field strength in Tesla.
    r : float
        Distance between the nuclei in meters (default is 1.02e-10 m, typical for an NH bond).
    nuc1 : str
        First nucleus (default is '1H').
    nuc2 : str
        Second nucleus (default is '15N').
    Deltasigma : float
        CSA of nuc2 in ppm (default is -160).
    theta : float
        Angle in radians between the nuc1-nuc2 bond and the unique axis of the axially symmetric CSA
        tensor of nuc2 (default is 17 degrees). It is **not** the angle with the magnetic field.
    func : function
        Function to calculate the spectral density (default is :func:`LS_iso`).
    f_args : list
        Arguments for the spectral density function, after ``w`` (default is ``([0.9], [1e-9, 1e-11])``).

    Returns
    -------
    eta_z : float
        Longitudinal cross-correlated relaxation rate in s^-1.
    eta_xy : float
        Transverse cross-correlated relaxation rate in s^-1.
    """
    d_val = d(r=r, nuc1=nuc1, nuc2=nuc2)
    c_val = c(Deltasigma=Deltasigma, nuc=nuc2)
    P2_costheta = (3 * np.cos(theta)**2 - 1) / 2
    J_0 = J(func, 0, f_args)
    J_nuc2 = J(func, omega(B, nuc2), f_args)
    eta_z = P2_costheta * d_val * c_val * B * 6 * J_nuc2
    eta_xy = P2_costheta * d_val * c_val * B * (4 * J_0 + 3 * J_nuc2)
    return eta_z, eta_xy

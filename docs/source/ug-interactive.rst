.. _sec;interactive:

The ``interactive`` subcommand
******************************

.. warning::

    The ``interactive`` subcommand requires to be run on a spectrometer workstation.
    The other subcommands can be run on any computer, included personal and processing stations.

This subcommand uses the name scheme of the two pulse sequences for T\ :sub:`1`\  and T\ :sub:`2`\  measurements provided with this package (`hsqct1etf3gptcwg1d.rav` and `hsqct2etf3gptcwg1d.rav`).

Let us assume we have a protein of 8.6 kDa (ubiquitin) and we want to measure T\ :sub:`1`\  and T\ :sub:`2`\  at 600 MHz.


-   The first experiment to be set up is the T\ :sub:`1`\ .  
    Set the sequence to `hsqct1etf3gptcwg1d.rav`. 
-   Calling the ``interactive`` subcommand as:
    ::

        t1t2ne interactive --MW 8.6 --Larmor 600

    will provide the user with the maximum expected delay (``d29``), and prompt to acquire a reference experiment with a short delay (``d31 = 20 us``).
    The longest delay is used for temperature compensation.

-   After acquiring the reference experiment, the user is prompted to provide the experiment number of the reference, phase it, and select the integration region.
    The instructions on how to use the GUIs can be found in :func:`klassez.processing.interactive_phase_1D` and :func:`klassez.anal.integrate` respectively.
   
    The software will then provide an estimate for ``d31`` as the one that provides a reduction to about 30% of the reference intensity. 

    .. note::

        This is the value that maximizes the `Fisher Information criterium`_ for a single exponential decay.

    .. _Fisher Information criterium: https://en.wikipedia.org/wiki/Fisher_information

-   After the user has acquired the T\ :sub:`1`\  experiment with the suggested delay, the software will integrate it in the same region provide a new estimate for the delay.
    The process is repeated until the obtained value falls within 10% of the suggested value. 
  
With the obtained T\ :sub:`1`\  value, also the suggested interscan delay for the hetNOE experiment is provided.

The same process is then repeated for the T\ :sub:`2`\  experiment, using the sequence `hsqct2etf3gptcwg1d.rav` and setting the ``l29`` and ``l31`` to the suggested initial values.
The only difference in this procedure is that the software will **NEVER** suggest to acquire a T\ :sub:`2`\  experiment with total CPMG time with a duty cycle larger than 250 ms with the Bruker library settings, to avoid damage to probe, or sample, or spectrometer hardware. 
See below the screen output of the interactive procedure for the ubiquitin and synuclein examples.

The software accepts several command line options to customize the procedure:

-   Parameters related to the acquisition of the experiments:

    -   ``--basedir``: the base directory of the experiments. This overrides the default current directory. If not set, the user will be prompted to enter it at the beginning of the procedure. The software will check that the specified directory exists.
    -   ``--xred``: the percent residual signal for the longest delay of the experiments. If not set, it will defaulto to 5% and 10% for T\ :sub:`1`\ and T\ :sub:`2`\  respectively.
    -   ``--nT``: the number of increments in the suggested vdlist for the T\ :sub:`1`\  experiment and T\ :sub:`1`\  T\ :sub:`2`\  experiments. Default is 8. If more than one value is provided, the first one will be used for the T\ :sub:`1`\  experiment, and the second one for the T\ :sub:`2`\  experiment.
    -   ``--logscale``: whether to use a logarithmic scale for the vdlist and vclist. Default is False, which means a linear scale will be used.
    -   ``--randomize``: whether to randomize the order of the values in the lists. Default is False.
    -   ``--Larmor``: the Larmor frequency of the spectrometer, in MHz. It will anyway be read from the configuration file of the spectrometer.
    -   ``--B0``: the magnetic field strength of the spectrometer, in Tesla. It will anyway be read from the configuration file of the spectrometer.
    -   ``--large``: whether to create the lists for the "large" sequence, which is optimized for short T2 times. Default is False.
    -   ``--small``: whether to create the lists for the "small" sequence, which is optimized for long T2 times. Default is False.

-   Parameters related to the estimation of the correlation times and order parameters:

    -   ``--S2``: the Lipari-Szabo order parameter S2 to use for the calculation of tau_c. In IDP mode, two values should be provide, else only one
    -   ``--MW``: the molecular weight of the protein in kDa, to be used for estimating the longest correlation time (tau_slow in the IDP model).
    -   ``--tau``: the correlation times to use for the estimation of the initial delays. In IDP mode, two values should be provided, else only one. If not set, they will be estimated from the MW. Otherwise, default T\ :sub:`1`\ and T\ :sub:`2`\  values will be used for the non-IDP model, and the three-tau model described in `Rezaei-Ghaleh et al.`_ for the IDP model.
    -   ``--idp``: whether the system under study is an intrinsically disordered protein (IDP). If set, the software will use the three-tau model described above. Default is False.

        -   If set, it will also select a longer delay in the cpmg for the T\ :sub:`2`\  experiment, optimized for the expected relaxation behavior of IDPs as described by `Bolognesi et al.`_.
        -   If set, it will also select a longer delay for the T\ :sub:`1`\  experiment, to avoid excessive heating, because cross-correlations are less important in IDPs.
        -   the ``--MW`` argument will be used to compute the slowest correlation time.
        -   ``--corr_window_idp``: the length of the correlation window for the IDP model, in residues. Default is 20.

    -   ``--T``: the temperature in Kelvin, to be used for estimating the taus from MW. Default is 298 K.

-   Parameters related to relaxation:

    -   ``--r``: the length of the 1H-15N bond in Angstroms. Default is 1.02 A.
    -   ``--Deltasigma``: the chemical shift anisotropy of the 15N nucleus in ppm. Default is -160 ppm.
    -   ``--nucs``: the nuclei to use for the calculation of the relaxation rates. Default is 1H and 15N.

.. code-block:: text

    Please enter the base directory for the experiment (default is current directory): relaxation_datasets/260324_Ubq_t1t2ne

    Starting the interactive setup of the T1 experiment...
    Acquire the reference spectrum first with d31 = 20u and d29 = 1.166 s.
    Please enter the reference spectrum number (default is 10): 20
    Line broadening applied: 9.4 Hz
    p0: 0.000, p1: 0.000, pv: 4.700

    Integrals saved in refspec.igrl.
    To achieve a reduction of the signal intensity of about 28%, try setting d31 to 647.55m
    Please enter the experiment number for the T1 experiment once it is done (default is 21): 
    p0: 0.000, p1: 0.000, pv: 4.700

    Iteration 0: Estimated R1 from the reference (20.00 u) and T1 spectra (0.585 s) with a ratio of 0.30: 2.04 s^-1
    Convergence achieved for T1 estimation. Estimated $R1_{ave}$ is 2.04 s.
    Set the recovery delay for the hetnOe experiment in the range 1.959 - 2.939.


    vdlist for T1 experiment:
    -------------------------
    20.00u
    161.14m
    322.25m
    483.37m
    644.49m
    805.61m
    966.72m
    1.12784

    Starting the interactive setup of the T2 experiment...
    Enter the d21 value in microseconds (default 450): 
    Enter the p30 value in microseconds (default 160): 
    With the chosen d21 and p30 values, the maximum CPMG block allowed by the duty cycle is 0.25 s.
    Acquire the reference spectrum first with l31 = 0 and l29=9.
    Please enter the reference spectrum number (default is 20): 30
    Line broadening applied: 9.4 Hz
    p0: 0.000, p1: 0.000, pv: 4.700

    Integrals saved in refspec.igrl.
    To achieve a reduction of the signal intensity of about 84%, try setting l31 to 9
    Please enter the experiment number for the T2 experiment once it is done (default is 31): 
    p0: 0.000, p1: 0.000, pv: 4.700

    Iteration 0: Estimated R2 from the reference (0.00 us) and T2 (152.64 ms), with ratio of 0.382: 6.31 s^-1
    To achieve a reduction of the signal intensity of about 84%, try setting l31 to 11
    Please enter the experiment number for the T2 experiment once it is done (default is 32): 
    p0: 0.000, p1: 0.000, pv: 4.700

    Iteration 1: Estimated R2 from the reference (0.00 us) and T2 (322.24 ms), with ratio of 0.161: 5.67 s^-1
    To achieve a reduction of the signal intensity of about 84%, try setting l31 to 13
    Please enter the experiment number for the T2 experiment once it is done (default is 33): 
    p0: 0.000, p1: 0.000, pv: 4.700

    Iteration 2: Estimated R2 from the reference (0.00 us) and T2 (288.32 ms), with ratio of 0.132: 7.02 s^-1
    To achieve a reduction of the signal intensity of about 84%, try setting l31 to 10
    Please enter the experiment number for the T2 experiment once it is done (default is 34): 
    p0: 0.000, p1: 0.000, pv: 4.700

    Iteration 3: Estimated R2 from the reference (0.00 us) and T2 (203.52 ms), with ratio of 0.221: 7.42 s^-1
    Convergence achieved for T2 estimation. Estimated $R2_{ave}$ is 7.42 s.


    The longest CPMG block for T2 for a residual signal of 30% should be 0.16 s, with 9 loops.
    Check if this is too long for your equipment before running the experiment

    vclist for T2 experiment:
    -------------------------
    0
    1
    2
    3
    5
    6
    7
    9



.. code-block:: text

    Please enter the base directory for the experiment (default is current directory): relaxation_datasets/260324_Synu_t1t2ne

    Starting the interactive setup of the T1 experiment...
    Acquire the reference spectrum first with d31 = 20u and d29 = 2.120 s.
    Please enter the reference spectrum number (default is 10): 6
    Line broadening applied: 9.4 Hz
    p0: 0.000, p1: 0.000, pv: 4.700

    Integrals saved in refspec.igrl.
    To achieve a reduction of the signal intensity of about 28%, try setting d31 to 1.17695
    Please enter the experiment number for the T1 experiment once it is done (default is 7): 
    p0: 0.000, p1: 0.000, pv: 4.700

    Iteration 0: Estimated R1 from the reference (20.00 u) and T1 spectra (1.420 s) with a ratio of 0.11: 1.53 s^-1
    To achieve a reduction of the signal intensity of about 28%, try setting d31 to 837.86m
    Please enter the experiment number for the T1 experiment once it is done (default is 8): 
    p0: 0.000, p1: 0.000, pv: 4.700

    Iteration 1: Estimated R1 from the reference (20.00 u) and T1 spectra (0.848 s) with a ratio of 0.27: 1.55 s^-1
    Convergence achieved for T1 estimation. Estimated $R1_{ave}$ is 1.55 s.
    Set the recovery delay for the hetnOe experiment in the range 2.577 - 3.866.


    vdlist for T1 experiment:
    -------------------------
    20.00u
    211.95m
    423.89m
    635.82m
    847.75m
    1.05969
    1.27162
    1.48355

    Starting the interactive setup of the T2 experiment...
    Using ".idp" sequence, which is optimized for long T2 times. d21 = 750u
    Enter the d21 value in microseconds (default 750): 450
    Enter the p30 value in microseconds (default 160): 
    With the chosen d21 and p30 values, the maximum CPMG block allowed by the duty cycle is 0.25 s.
    Alert: the longest CPMG block for a residual signal of 30% is 0.39 s, which is likely too long for any equipment.
    Setting the maximum CPMG block to 0.246 s
    With this maximum CPMG block, the expected residual signal is 53%.
    Acquire the reference spectrum first with l31 = 0 and l29=14.
    Please enter the reference spectrum number (default is 20): 10
    Line broadening applied: 9.4 Hz
    p0: 0.000, p1: 0.000, pv: 4.700

    Integrals saved in refspec.igrl.
    To achieve a reduction of the signal intensity of about 53%, try setting l31 to 14
    Please enter the experiment number for the T2 experiment once it is done (default is 11): 
    p0: 0.000, p1: 0.000, pv: 4.700

    Iteration 0: Estimated R2 from the reference (0.00 us) and T2 (152.64 ms), with ratio of 0.569: 3.69 s^-1
    Convergence achieved for T2 estimation. Estimated $R2_{ave}$ is 3.69 s.


    The longest CPMG block for T2 for a residual signal of 53% should be 0.17 s, with 10 loops.
    Check if this is too long for your equipment before running the experiment

    vclist for T2 experiment:
    -------------------------
    0
    1
    2
    4
    5
    7
    8
    10




.. _Bolognesi et al.: https://doi.org/10.1016/j.pnmrs.2025.101577
.. _Rezaei-Ghaleh et al.: https://doi.org/10.1002/anie.201808172

.. seealso:: 

   :class:`t1t2ne.scripts.t1t2ne_interactive`

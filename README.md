# Mobility of monolayer MoS2: planar-alignment model

Companion code for the manuscript "Thickness Scaling of Electron Mobility
in MoS2 Transistor Channels: Planar Alignment, Dielectric Screening, and
Remote Phonon Scattering" (E. A. Tarasenko).

The single script `mobility_2d_final.py` reproduces every quantitative
result of the paper:

- Table 1 - electron mobility of suspended MoS2 vs ultrathin Si (T = 300 K)
- Table 2 - monolayer mobility on suspended / h-BN / SiO2 / HfO2 (T = 300 K)
- the crossover thickness t_cross (mu_MoS2 = mu_Si)
- the impurity-free phonon ceiling of the monolayer
- Figure 1 (fig_mos2_2d_M4.png)

## Requirements

Python 3.8+ with `numpy` and `matplotlib`.

## Usage

```
python mobility_2d_final.py
```

The script prints both tables, the crossover thickness and the phonon
ceiling, and saves `fig_mos2_2d_M4.png`.

## Model summary

The total drift mobility follows Matthiessen's rule with four channels:
longitudinal acoustic phonons, intrinsic optical phonons (renormalized by
the planar-alignment parameter eta_2D), substrate surface-optical (SO)
phonons, and charged-impurity scattering with dielectric screening
(mu_imp proportional to eps_env^2). All parameters are taken from the
literature, except the acoustic-phonon prefactor mu_ac,0 = 1150
cm^2/(V s), the single calibrated constant of the model.

# A script to plot the tracer density from the 
# Bryan Fritsch bubble test

import matplotlib.pyplot as plt
from netCDF4 import Dataset
from os.path import abspath, dirname
from tomplot import (set_tomplot_style, plot_convergence,
                     only_minmax_ticklabels, tomplot_legend_ax,
                     tomplot_legend_fig)
import numpy as np

set_tomplot_style()

order = 1
#order = 0

dxz = 50

SIQN_config = '16x1'
#SIQN_config = '2x2'

# For results on the previous branch
#results_dir = '/data/home/ta440/firedrake_pip_29_1_26/gusto/gusto_conservative_transport/paper_test_suite/bryan_fritsch/'
#base_file_name = 'bryan_fritsch_linear_mX0_16x1'

# Results in the current branch
results_dir = ''
base_file_name = f'bryan_fritsch_{SIQN_config}'

# ---------------------------------------------------------------------------- #
# Directory for results and plots
# ---------------------------------------------------------------------------- #
plot_dir = f'{abspath(dirname(__file__))}/figures'
plot_name = f'{plot_dir}/bryan_fritsch_order_{order}_{SIQN_config}_tracer_density.png'

# Advective result:
adv_dirname = f'{base_file_name}_advective_order_{order}_dxz_{dxz}'
nc = Dataset(f'{results_dir}results/{adv_dirname}/diagnostics.nc')

times = np.asarray(nc['time'])

T_wv = nc.groups['TracerDensity_water_vapour_rho']
Twv = T_wv['total'][:]
T_cw = nc.groups['TracerDensity_cloud_water_rho']
Tcw = T_cw['total'][:]

Td_adv = Twv + Tcw
Td_adv_diff = np.abs(Td_adv - Td_adv[0])/Td_adv[0]

# Conservative tracer result:
con_dirname = f'{base_file_name}_conservative_order_{order}_dxz_{dxz}'
conservative_nc = Dataset(f'{results_dir}results/{con_dirname}/diagnostics.nc')

T_wv = conservative_nc.groups['TracerDensity_water_vapour_rho']
Twv = T_wv['total'][:]
T_cw = conservative_nc.groups['TracerDensity_cloud_water_rho']
Tcw = T_cw['total'][:]

Td_con = Twv + Tcw
Td_con_diff = np.abs(Td_con - Td_con[0])/Td_con[0]

print('End Td diff for advective', Td_adv_diff[-1])
print('End Td diff for conservative', Td_con_diff[-1])

# Plot these tracer densities
fig, ax = plt.subplots(1, 1, figsize=(7, 5))
plt.semilogy(times, Td_adv_diff, label='advective', c='r')
plt.semilogy(times, Td_con_diff, label='conservative', c='b')
plt.xlabel('Time (s)', size = 16)
#plt.ylabel('Relative change in tracer density', size=16)
#plt.ylabel(r"$|M(t)-M(0)|/M(0)$", size=16)
plt.ylabel(r"$\Delta M$", size=16)
plt.gca().ticklabel_format(axis='x',useMathText=True)
plt.legend(loc='center', prop={'size': 16}, bbox_to_anchor=(0.75, 0.4), framealpha=1)
ax.set_xlim([0,1000])
ax.set_ylim([1e-16, 1e-5])
plt.grid()

#tomplot_legend_ax(ax, location='bottom')

print(f'Saving figure to {plot_name}')
plt.savefig(plot_name, dpi=500, bbox_inches='tight')
plt.close()

# Also plot the Courant number for fun ... 
# Do this next!
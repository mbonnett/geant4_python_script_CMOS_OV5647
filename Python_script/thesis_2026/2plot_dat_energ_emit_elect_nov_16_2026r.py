# -*- coding: utf-8 -*-
"""
Created on Tue Apr 29 08:03:31 2025
Revisado 16-nov-2026: normalizacion a suma 1, chi2 con definicion de error explicita (+ delta*), sin K-S ni R2,
Q-Q en energia, corte Cs137 > 50 keV. Ejecutar una vez con source='Sr90' y otra con source='Cs137'.

@author: mikb
"""

import numpy as np
from io import StringIO
import os
import random
from scipy import stats
from scipy.spatial.distance import cdist
from scipy.signal import find_peaks, peak_widths
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from scipy.interpolate import interp1d
from metricas_espectros import (metricas, analiza_bajas_energias, guarda_metricas, escribe_tabla, compara, resumen,
                                chi2_vs_delta, delta_chi2_uno, qq_energia, figura_diferencia)

RUTA_JSON = 'C:/dat_2025/comp_spectr1/metricas_espectros.json'

# Set image dimensions
width = 2592   # 32 * x
height = 1944

# Initialize empty RGB data arrays
rgb_data_s = np.zeros((height, width))
rgb_data_s2 = np.zeros((height, width))

# Energy conversion constants
pair_eh = 3.6  # eV per electron-hole pair
emax = 4300    # ADC maximum (well capacity)
emin = 5       # ADC minimum
strE = f'eh_{pair_eh}eV'
print(strE)


# Radiation source to use: 'Sr90' or 'Cs137'
source = 'Sr90'
E_CUT_KEV = 50.0 if source == 'Cs137' else 0.0

# Reference curve (digitized from a figure) -- one file per source
REF_FILES = {'Cs137': 'C:/dat_2025/comp_spectr1/data112p1_Cs137.csv',
             'Sr90':  'C:/dat_2025/comp_spectr1/data122pp_Sr90.csv'}
reference_data_path = REF_FILES[source]
print(f"Loading reference data for {source}: {reference_data_path}")
# Cargar la imagen
background_img = mpimg.imread('C:/dat_2025/comp_spectr1/'+source+'_beta0.png')  # Asegúrate de que la ruta es correcta

# Flags for statistical labels
Peak_Ba137m = 0
chi2_label = 1
kS_label = 1

bin_hist = 50  # Number of histogram bins
bin_comp = 50

# Load reference energy and counts
try:
    reference_data = np.loadtxt(reference_data_path, delimiter=',')
    ref_energy = reference_data[:, 0]
    ref_counts = reference_data[:, 1]
except Exception as e:
    print(f"Error loading with numpy: {e}")
    ref_energy = []
    ref_counts = []
    with open(reference_data_path, 'r') as f:
        for line in f:
            parts = line.strip().split(',')
            if len(parts) == 2:
                ref_energy.append(float(parts[0]))
                ref_counts.append(float(parts[1]))
    ref_energy = np.array(ref_energy)
    ref_counts = np.array(ref_counts)

# Sort reference data by energy
ref_sort_idx = np.argsort(ref_energy)
ref_energy = ref_energy[ref_sort_idx]
ref_counts = ref_counts[ref_sort_idx]

xnew = np.linspace(ref_energy.min(), ref_energy.max(), 2400, endpoint=True)
# Define interpolators.
f_linear = interp1d(ref_energy, ref_counts)

ref_x, ref_y = xnew, f_linear(xnew)
        

print(f"Reference data loaded: {len(ref_energy)} points")

# Set simulation parameters depending on the source
if source == 'Sr90':
    winback = '0'
    fecha = '2023_Oct_24_23h'
    ev = 1514000  # total simulated energy in eV
    tim = ev / 3028  # estimated time duration
    evt = f"{winback}_ev{ev}"
    nfrm = 1
    z_count = 1

elif source == 'Cs137':
    winback = '0'
    fecha = '2023_Oct_23_23h'
    ev = 3811000
    tim = ev / 7622
    evt = f"{winback}_ev{ev}"
    nfrm = 1
    z_count = 1

# Levels (z-distances) to simulate
level_z = list(range(z_count))

# Flags for log scale plotting
log_x = 0
log_y = 0
densi = 0

# Enable logarithmic Y-axis only for Cs137
if source == 'Cs137':
    log_y = 1

# Define main directory and data file name pattern
path_main = 'C:/dat_2025/gammas/'
path_name1 = f'data_{source}_pixl_thickZ_2um_{z_count}level_{winback}_100um_ev{ev}/'

# Output directory for processed data
dirfile = f'C:/dat_2025/comp_spectr1/count_sim_{source}_{nfrm}f_{evt}'

# ADC conversion reference unit
U_eV = 1000000

# Create directory if it doesn't exist
try:
    os.makedirs(dirfile)
except FileExistsError:
    pass


# Initialize dictionary to store particle-specific data
particle_data = {}

# Define particles to process and their colors
particle_list = ['electron', ]  # Add 'gamma' or others as needed
particle_colors = {'electron': 'C3', 'gamma': 'C2'}

# Function to convert ADC to energy in keV
def adc_to_energy_kev(adc_values):
    return (adc_values * (emax - emin) / 1023.0 + emin) * pair_eh / 1000

# Function to convert energy in keV to ADC
def energy_kev_to_adc(energy_values_kev):
    return (energy_values_kev * 1000 / pair_eh - emin) * 1023.0 / (emax - emin)

# General parameters
font_size = 28

# Process data for each particle and Z-level
for particle_name in particle_list:
    for z in level_z:
        path_name2 = f'data_{source}_pixl_thickZ_2um_distSD_{z}mm_{z_count}level_csv_tar_bz/'
        type_particle = f'_emit_{particle_name}'
        column = [0]

        # Allocate space for histograms (raw and full range)
        data_cnt_adc = np.zeros((2, 1024), dtype=np.int64)
        data_cnt_adc_f = np.zeros((2, 1000000), dtype=np.int64)

        # Loop through all frames
        for n in range(nfrm):
            tmpfile = os.path.join(path_main, path_name1, path_name2,
                                   f'pixel{n}_SD{z}mm_{source}{type_particle}.csv')
            data = np.atleast_1d(np.loadtxt(tmpfile, delimiter='\t', skiprows=1, usecols=column))

            if data.size == 0:
                print('Empty data file.')
                dat_adc = (U_eV * 0.0 / pair_eh)
                data_adc = np.uint64(np.clip((dat_adc - emin) * 1023.0 / (emax - emin), 0, 1023))
                data_adc_f = np.uint64(np.clip((dat_adc - emin) * 1023.0 / (emax - emin), 0, 1000000))
                print('ADC max: 0')
            else:
                print(f'Max value = {data.max()} MeV')
                dat_adc = (data / pair_eh) * U_eV
                data_adc = np.uint64(np.clip((dat_adc - emin) * 1023.0 / (emax - emin), 0, 1023))
                data_adc_f = np.uint64(np.clip((dat_adc - emin) * 1023.0 / (emax - emin), 0, 2 * int(dat_adc.max())))
                print(f'ADC max: {int(data_adc_f.max())}')

            # Build histograms (compressed and extended)
            adc_n = np.unique(data_adc, return_counts=True)
            adc_n_f = np.unique(data_adc_f, return_counts=True)

            for j in range(adc_n[0].size):
                data_cnt_adc[0, int(adc_n[0][j])] = adc_n[0][j]
                data_cnt_adc[1, int(adc_n[0][j])] += adc_n[1][j]

            for j in range(adc_n_f[0].size):
                data_cnt_adc_f[0, int(adc_n_f[0][j])] = adc_n_f[0][j]
                data_cnt_adc_f[1, int(adc_n_f[0][j])] += adc_n_f[1][j]

            print(f"Frame {n}: Max bin = {data_cnt_adc[0].max()}, Max count = {data_cnt_adc[1].max()}")
            print(f"Frame {n} (full): Max bin = {data_cnt_adc_f[0].max()}, Max count = {data_cnt_adc_f[1].max()}")

        # Total number of events detected
        event_dect = data_cnt_adc[1].sum()
        event_dect_f = data_cnt_adc_f[1].sum()

        # Store processed data for the particle
        particle_data[particle_name] = {
            'data_energy': data.copy(),
            'data_cnt_adc_f': data_cnt_adc_f.copy(),
            'event_dect_f': event_dect_f,
            'color': particle_colors[particle_name]
        }

        # Save histograms
        dirsave_plt_sim = f'adc_count_sim_{source}_{nfrm}f{type_particle}'
        os.makedirs(os.path.join(dirfile, dirsave_plt_sim), exist_ok=True)

        np.savez_compressed(f"{dirfile}/{dirsave_plt_sim}/{source}_{particle_name}_ev{ev}_z{str(z).zfill(3)}.npz", data_cnt_adc)
        np.savez_compressed(f"{dirfile}/{dirsave_plt_sim}/{source}_full_{particle_name}_ev{ev}_z{str(z).zfill(3)}.npz", data_cnt_adc_f)
        print(f"Saved: {dirfile}/{dirsave_plt_sim}/{source}_{particle_name}_ev{ev}_z{str(z).zfill(3)}.npz")
        
        
        # Determine histogram bin settings
        if bin_hist == 0:
            str_bin = ''
        else:
            str_bin = f'_bin{bin_hist}'
        
        max_adc = np.max([data_cnt_adc[0].max(), data_cnt_adc_f[0].max()]) + 1
        max_adc = np.uint64(max_adc)
        min_adc = 0
        
        # Trim the histogram arrays
        if min_adc <= 2:
            d_cnt_sim1 = data_cnt_adc[:, :data_cnt_adc[0].size - min_adc]
            d_cnt_sim2 = data_cnt_adc_f[:, :data_cnt_adc_f[0].size - min_adc]
        else:
            d_cnt_sim1 = data_cnt_adc[:, min_adc - 2:data_cnt_adc[0].size - 2]
            d_cnt_sim2 = data_cnt_adc_f[:, min_adc - 2:data_cnt_adc_f[0].size - 2]
        
        # Define bin edges
        nbins_adc = int(np.min([data_cnt_adc[0].max(), data_cnt_adc_f[0].max()]) - min_adc + 1)
        
        if bin_hist > 1 and bin_hist < nbins_adc:
            nbins_adc = np.arange(min_adc, max_adc + 1, (max_adc - min_adc) / bin_hist)
        else:
            nbins_adc = np.arange(min_adc, max_adc + 1)
        
        if log_x:
            nbins_adc = np.logspace(np.log10(min_adc + 1), np.log10(max_adc + 1),
                                    int((max_adc - min_adc) / bin_hist) + 1)
        
        # Begin plotting
        plt.figure(figsize=(15, 9.5))
        fig, ax0 = plt.subplots(figsize=(14.5, 9.5))
        
        # Convert ADC bins to energy in keV
        energy_bins_kev = adc_to_energy_kev(nbins_adc)
        energy_values_kev = adc_to_energy_kev(data_cnt_adc_f[0])
        
        # Plot the histogram using simulation data
        ax0.hist(
            energy_values_kev,
            weights=data_cnt_adc_f[1],
            bins=energy_bins_kev,
            density=densi,
            histtype='step',
            log=log_y,
            color=particle_colors[particle_name],
            linewidth=2.5,
            label=f'Sim {source} all {particle_name}\nTime = {tim:.2f} s\nEvents = {event_dect_f}'
        )
        
        # Configure main plot appearance
        ax0.grid(True)
        if log_y:
            ax0.set_yscale('log')
        if log_x:
            ax0.set_xscale('log')
        
        ax0.tick_params(axis='x', labelsize=font_size)
        ax0.tick_params(axis='y', labelsize=font_size)
        ax0.set_xlabel('Energy (keV)', fontsize=font_size - 2)
        ax0.set_ylabel('Count in all frames', fontsize=font_size)
        ax0.legend(fontsize=font_size)
        
        # Add top axis for ADC values
        ax_twin = ax0.twiny()
        ax_twin.plot(energy_kev_to_adc(energy_values_kev), data_cnt_adc_f[1] * 0.0, color='white', linewidth=0.001)
        ax_twin.set_xlabel('ADC', fontsize=font_size)
        ax_twin.tick_params(axis='x', labelsize=font_size)
        
        # Set title based on whether log scale is used
        if log_y:
            title = f'adc_count_z{str(z).zfill(3)}_log_y_t{tim:.2f}s{str_bin}'
        else:
            title = f'adc_count_z{str(z).zfill(3)}_t{tim:.2f}s{str_bin}'
        
        fig.tight_layout()
        plt.savefig(f"{dirfile}/plot_{source}_{title}_{min_adc}ADC{type_particle}.png", dpi=150)
        plt.savefig(f"{dirfile}/plot_{source}_{title}_{min_adc}ADC{type_particle}.pdf", dpi=150)
        plt.show()
        
# Create combined histogram if both 'electron' and 'gamma' data are available
if 'electron' in particle_data and 'gamma' in particle_data:

    electron_data = particle_data['electron']['data_cnt_adc_f']
    gamma_data = particle_data['gamma']['data_cnt_adc_f']

    # Get maximum ADC values from both datasets
    max_adc_e = np.max(electron_data[0]) + 1
    max_adc_g = np.max(gamma_data[0]) + 1
    max_adc = np.uint64(max(max_adc_e, max_adc_g))
    min_adc = 0

    # Define histogram bin edges
    if bin_hist > 1:
        nbins_adc = np.arange(min_adc, max_adc + 1, (max_adc - min_adc) / bin_hist)
    else:
        nbins_adc = np.arange(min_adc, max_adc + 1)

    if log_x:
        nbins_adc = np.logspace(np.log10(min_adc + 1), np.log10(max_adc + 1), int((max_adc - min_adc) / bin_hist) + 1)

    # Convert bins to energy (keV)
    energy_bins_kev = adc_to_energy_kev(nbins_adc)

    # Convert ADC to energy for each particle
    electron_energy_kev = adc_to_energy_kev(electron_data[0])
    gamma_energy_kev = adc_to_energy_kev(gamma_data[0])

    # Create the combined histogram figure
    plt.figure(figsize=(15, 9.5))
    fig_combined, ax_combined = plt.subplots(figsize=(14.5, 9.5))

    # Plot electron histogram
    ax_combined.hist(
        electron_energy_kev, weights=electron_data[1],
        bins=energy_bins_kev, density=densi, histtype='step',
        log=log_y, color=particle_data['electron']['color'], linewidth=2.5,
        label=f"Electron: {particle_data['electron']['event_dect_f']} events"
    )

    # Plot gamma histogram
    ax_combined.hist(
        gamma_energy_kev, weights=gamma_data[1],
        bins=energy_bins_kev, density=densi, histtype='step',
        log=log_y, color=particle_data['gamma']['color'], linewidth=2.5,
        label=f"Gamma: {particle_data['gamma']['event_dect_f']} events"
    )

    # Combine both datasets
    combined_adc_values = []
    combined_weights = []

    for i in range(len(electron_data[0])):
        if electron_data[1][i] > 0:
            combined_adc_values.append(electron_data[0][i])
            combined_weights.append(electron_data[1][i])

    for i in range(len(gamma_data[0])):
        if gamma_data[1][i] > 0:
            combined_adc_values.append(gamma_data[0][i])
            combined_weights.append(gamma_data[1][i])

    combined_adc_values = np.array(combined_adc_values)
    combined_weights = np.array(combined_weights)
    combined_energy_kev = adc_to_energy_kev(combined_adc_values)

    # Plot combined histogram
    total_events = particle_data['electron']['event_dect_f'] + particle_data['gamma']['event_dect_f']
    ax_combined.hist(
        combined_energy_kev, weights=combined_weights,
        bins=energy_bins_kev, density=densi, histtype='step',
        log=log_y, color='blue', linewidth=2.5,
        label=f"Electron + Gamma: {total_events} events"
    )

    # Configure plot
    ax_combined.grid(True)
    if log_y:
        ax_combined.set_yscale('log')
    if log_x:
        ax_combined.set_xscale('log')

    ax_combined.tick_params(axis='x', labelsize=font_size)
    ax_combined.tick_params(axis='y', labelsize=font_size)
    ax_combined.set_xlabel('Energy (keV)', fontsize=font_size - 2)
    ax_combined.set_ylabel('Count in all frames', fontsize=font_size)
    ax_combined.legend(fontsize=font_size)

    # Add upper axis for ADC scale
    ax_twin_combined = ax_combined.twiny()
    ax_twin_combined.plot(energy_kev_to_adc(combined_energy_kev), combined_weights * 0.0, color='white', linewidth=0.001)
    ax_twin_combined.set_xlabel('ADC', fontsize=font_size)
    ax_twin_combined.tick_params(axis='x', labelsize=font_size)

    # Add title and save figure
    fig_combined.suptitle(f"Combined Histogram: Electron + Gamma ({source})", fontsize=font_size)
    fig_combined.tight_layout()
    plt.savefig(f"{dirfile}/combined_histogram_electron_gamma_{source}_z{str(z).zfill(3)}.png", dpi=150)
    plt.savefig(f"{dirfile}/combined_histogram_electron_gamma_{source}_z{str(z).zfill(3)}.pdf", dpi=150)
    plt.show()

    print(f"Combined histogram saved at: {dirfile}/combined_histogram_electron_gamma_{source}_z{str(z).zfill(3)}.png")

else:
    print("No electron and/or gamma data found to create combined histogram.")

# Plot reference data
font_size = 28
plt.figure(figsize=(15, 9.5))
fig_ref, ax_ref = plt.subplots(figsize=(14.5, 9.5))
# Mostrar la imagen de fondo
ax_ref.imshow(background_img, extent=[0, 10, 0, 5], aspect='auto')  # Ajusta 'extent' según tus datos
ax_ref.axis('off')  # Opcional: Oculta los ejes
#plt.show()
'''
# Plot reference data
ax_ref.step(ref_energy, ref_counts, where='mid',
              color='k', linewidth=3.5,
              label=f'{source} Ref_data $e^-$')
ax_ref.grid(True)
if log_y:
    ax_ref.set_yscale('log')

ax_ref.tick_params(axis='x', labelsize=font_siz)
ax_ref.tick_params(axis='y', labelsize=font_siz)

ax_ref.set_xlabel('Energy (MeV)', fontsize=font_siz)
ax_ref.set_ylabel('Normalized Counts', fontsize=font_siz)
ax_ref.legend(fontsize=font_siz-2)
'''
title_ref = f"Electron Spectrum Reference {source}"
fig_ref.suptitle(title_ref, fontsize=font_size)

#Guardar y mostrar la figura
fig_ref.tight_layout()
plt.savefig(f"{dirfile}/{source}_electron_spectrum_reference.png", dpi=150)
plt.savefig(f"{dirfile}/{source}_electron_spectrum_reference.pdf", dpi=150)
plt.show()


# Plot setup for electron spectrum comparison
font_size = 28
plt.figure(figsize=(15, 9.5))
fig_compare, ax_compare = plt.subplots(figsize=(14.5, 9.5))

# Proceed only if electron data is available
if 'electron' in particle_data:
    electron_data = particle_data['electron']['data_cnt_adc_f']
    electron_energy = particle_data['electron']['data_energy']

    # Convert ADC to energy in MeV
    sim_energy = (electron_data[0] * (emax - emin) / 1023.0 + emin) * pair_eh / U_eV
    sim_counts = electron_data[1]

    # Sort for interpolation
    sort_idx = np.argsort(sim_energy)
    sim_energy = sim_energy[sort_idx]
    sim_counts = sim_counts[sort_idx]
    
    if source == 'Cs134':
        counts, bins_si = np.histogram(electron_energy, bins=2400)
        energy = 0.5 * (bins_si[1:] + bins_si[:-1])
        counts_smooth = np.copy(counts)
    
        # Detect peaks
        peaks, _ = find_peaks(counts, prominence=500, width=0.01)
        results = peak_widths(counts, peaks, rel_height=0.95)
        widths = results[0]
        left_edges = energy[np.floor(results[2]).astype(int)]
        right_edges = energy[np.ceil(results[3]).astype(int)]
        left_edges[0] = 0

        # Print detected peak ranges
        for i in range(len(peaks)):
            print(f"Peak {i+1}: Energy = {energy[peaks[i]]:.3e} keV, Range = [{left_edges[i]:.3e}, {right_edges[i]:.3e}] keV")

    # Special peak removal for Cs134
    if Peak_Ba137m and source == 'Cs134':
        # Remove peaks using interpolation
        for start, end in zip(left_edges, right_edges):
            mask = (energy >= start) & (energy <= end)
            counts_smooth[mask] = np.interp(energy[mask], energy[~mask], counts_smooth[~mask])

        # Generate histogram to match reference data
        sim_counts, bins_sim = np.histogram(energy, weights=counts_smooth, bins=bin_comp)
        sim_energy = 0.5 * (bins_sim[1:] + bins_sim[:-1])
    else:      
        if source == '':
            # Eliminar el 1er picos (interpolación en sus rangos)
            for start, end in zip(left_edges[:1], right_edges[:1]):
                mask = (energy >= start) & (energy <= end)
                counts_smooth[mask] = np.interp(energy[mask],
                                               energy[~mask],
                                               counts_smooth[~mask])
            
            #sim_counts, bins_sim = np.histogram(electron_energy, bins=bin_comp)
            #if source == 'Cs137': sim_counts[0]=sim_counts[1]
            sim_counts, bins_sim = np.histogram(energy, weights=counts_smooth, bins=bin_comp)
            sim_energy = 0.5*(bins_sim[1:]+bins_sim[:-1])
        else:
            if source == 'Cs137':
                analiza_bajas_energias(electron_energy, ref_x, ref_y, bin_comp=bin_comp,
                                       e_cut_keV=E_CUT_KEV, outdir=dirfile)   # chi2 del espectro completo: se calcula dentro
            sel = electron_energy >= E_CUT_KEV / 1000.0          # Sr90: E_CUT=0 -> no cambia nada
            sim_counts, bins_sim = np.histogram(electron_energy[sel], bins=bin_comp)
            sim_energy = 0.5 * (bins_sim[1:] + bins_sim[:-1])
    
    ref_counts, bins_ref = np.histogram(ref_x, weights=ref_y, bins=bins_sim)
    #if source == 'Cs137': ref_counts[0]=ref_counts[1]
    ref_energy = 0.5*(bins_ref[1:]+bins_ref[:-1])

    # Normalize both spectra by area under the curve
    sim_counts_norm0 = sim_counts / np.sum(sim_counts)
    ref_counts_norm0 = ref_counts / np.sum(ref_counts)

    # Both histograms share the same bins, so 'equal area' == equal sum (unit sum).
    # (Before: trapezoid area; with 57 % of the Cs137 electrons in the first bin that rescaled the simulation by ~1.37.)
    sim_counts_normalized = sim_counts_norm0.copy()
    ref_counts_normalized = ref_counts_norm0.copy()
    print(f"Sum of normalized spectra: sim = {sim_counts_normalized.sum():.6f}, ref = {ref_counts_normalized.sum():.6f}")

    # Plot both normalized spectra
    delta_E = sim_energy[1] - sim_energy[0]
    print(f"Bin width ΔE = {delta_E:.5f} MeV")

    ax_compare.step(ref_energy, ref_counts_normalized, where='mid',
                    color='C3', linewidth=2.5,
                    label=f'{source} Ref Data $e^-$')#' (normalized)')

    ax_compare.step(sim_energy, sim_counts_normalized, where='mid',
                    color='C9', linewidth=2.5,
                    label=f'{source} Simulation $e^-$')#'(normalized)')

    # Configure plot
    #ax_compare.grid(True)
    if log_y:
        ax_compare.set_yscale('log')

    ax_compare.tick_params(axis='x', labelsize=font_size)
    ax_compare.tick_params(axis='y', labelsize=font_size)
    ax_compare.set_xlabel('Energy (MeV)', fontsize=font_size)
    ax_compare.set_ylabel('Normalized Counts', fontsize=font_size)
    ax_compare.legend(fontsize=font_size - 4)
    #fig_compare.suptitle(f"Electron Spectrum Comparison {source} (Normalized)", fontsize=font_size)


    # Ensure unique values for interpolation
    unique_indices = np.unique(sim_energy, return_index=True)[1]
    unique_sim_energy = sim_energy[unique_indices]
    unique_sim_counts = sim_counts_normalized[unique_indices]

    # Sort values for interpolation
    sort_indices = np.argsort(unique_sim_energy)
    unique_sim_energy = unique_sim_energy[sort_indices]
    unique_sim_counts = unique_sim_counts[sort_indices]

    if len(unique_sim_energy) > 1:
        try:
            interp_sim_counts = np.zeros_like(ref_counts_normalized)

            # Limit interpolation to overlapping energy range
            ref_mask = (ref_energy >= np.min(unique_sim_energy)) & (ref_energy <= np.max(unique_sim_energy))

            interp_sim_counts[ref_mask] = np.interp(
                ref_energy[ref_mask], unique_sim_energy, unique_sim_counts
            )

            # Mask valid points for statistics
            valid_mask = ref_mask & (interp_sim_counts > 0) & (ref_counts_normalized > 0)

            if np.sum(valid_mask) > 1:
                ref_valid = ref_counts_normalized[valid_mask]
                sim_valid = interp_sim_counts[valid_mask]
                energy_valid = ref_energy[valid_mask]

                # Chi² test with error propagation
                total_ref_counts = np.sum(ref_counts)
                total_sim_counts = np.sum(sim_counts)

                ref_errors = np.sqrt(ref_counts[valid_mask]) / total_ref_counts
                sim_errors = np.sqrt(sim_counts[valid_mask]) / total_sim_counts
                combined_errors = np.sqrt(ref_errors ** 2 + sim_errors ** 2)
                combined_errors = np.maximum(combined_errors, 1e-10)  # prevent division by zero

                chi2 = np.sum(((ref_valid - sim_valid) ** 2) / (combined_errors ** 2))
                dof = np.sum(valid_mask) - 1
                chi2_reduced = chi2 / dof if dof > 0 else chi2

                try:
                    p_value = stats.chi2.sf(chi2, dof)
                    has_p_value = True
                except ImportError:
                    p_value = None
                    has_p_value = False

                # Chi² annotation: value, ndf and error definition (NO p-value, NO 'significant' wording)
                chi2_text = f'χ² = {chi2:.1f} / {dof} dof  (σᵢ = √nᵢ/N)'

                # Complete comparison with the same inputs (cross-check + T_ref + delta*)
                _cmp = compara(electron_energy, ref_x, ref_y, bin_comp=bin_comp, e_cut_keV=E_CUT_KEV)
                print(resumen(_cmp, f'{source} (compara)'))
                if abs(_cmp['chi2'] - chi2) > 1e-6 * max(1.0, chi2):
                    print(f"WARNING: chi2 of compara() ({_cmp['chi2']:.4f}) differs from the script ({chi2:.4f})")
                delta_star = _cmp['delta_star']

                # Print results to console
                print("\nChi-square test results:")
                print(f"Chi-square: {chi2:.4f}")
                print(f"Degrees of freedom: {dof}")
                print(f"Reduced chi-square: {chi2_reduced:.4f}")
                print(f"p-value: {p_value:.3e}  (NOT a goodness of fit: reference errors are not statistical)")

                # Save to file
                result_path = f"{dirfile}/{source}_chi_square_results.txt"
                with open(result_path, "w", encoding="utf-8") as f:
                    f.write("Statistical Comparison Results: Simulated vs Reference\n")
                    f.write("=" * 60 + "\n\n")
                    f.write(f"Method: Chi-square, sigma_i = sqrt(n_i)/N (simulation and reference in quadrature)\nSource: {source}\nSimulation date: {fecha}\nSimulation energy cut: {E_CUT_KEV:g} keV\n\n")
                    f.write(f"- Chi²: {chi2:.6f}\n")
                    f.write(f"- Degrees of freedom: {dof}\n")
                    f.write(f"- Chi²/dof: {chi2_reduced:.6f}\n")
                    f.write(f"- p-value: {p_value:.6e} (not a goodness of fit)\n")
                    f.write(f"- T_ref (sum of reference bin contents): {np.sum(ref_counts):.6g}\n")
                    f.write(f"- delta* (chi2/ndf = 1): {100*delta_star:.2f} %\n")
                    for d_, x2_, nd_, red_, p_ in _cmp['tabla']:
                        f.write(f"- delta_ref = {100*d_:.0f} %: chi2/ndf = {red_:.3f}, p = {p_:.3g}\n")
                    f.write(f"\nEnergy Range: {min(energy_valid):.6f} - {max(energy_valid):.6f} MeV\n")
                    f.write(f"Points used: {np.sum(valid_mask)}\n")

                print(f"Results saved to: {result_path}")
        except Exception as e:
            print(f"Could not calculate statistics: {e}")


        try:
            # Cumulative distributions for CDF distance and Wasserstein distance
            valid_points = np.where(valid_mask)[0]
            sorted_ref_energy = ref_energy[valid_points]
            sorted_ref_counts = ref_counts[valid_points]
            sorted_sim_counts = interp_sim_counts[valid_points]

            # Ensure all arrays are the same length
            min_length = min(len(sorted_ref_counts), len(sorted_sim_counts))
            sorted_ref_energy = sorted_ref_energy[:min_length]
            sorted_ref_counts = sorted_ref_counts[:min_length]
            sorted_sim_counts = sorted_sim_counts[:min_length]

            # Normalize to get probability distributions
            ref_counts_norm = sorted_ref_counts / np.sum(sorted_ref_counts)
            sim_counts_norm = sorted_sim_counts / np.sum(sorted_sim_counts)

            # Cumulative distributions
            ref_cumsum = np.cumsum(ref_counts_norm)
            sim_cumsum = np.cumsum(sim_counts_norm)

            print(f"CDF lengths: Reference={len(ref_cumsum)}, Simulation={len(sim_cumsum)}")

            # Calculate spectrum metrics and save to JSON
            m = metricas(energy_valid, ref_valid, sim_valid)
            guarda_metricas(source, chi2, dof, m, RUTA_JSON,
                            extra=dict(delta_star=delta_star, T_ref=np.sum(ref_counts), T_sim=np.sum(sim_counts), e_cut_keV=E_CUT_KEV))
            ks_text = "max|ΔCDF| = %.3f" % m['D_max']
            w_text = "Wasserstein distance: %.1f keV" % m['wasserstein_keV']

            # Update the plot annotation with the results
            if chi2_label and kS_label:
                arrow_props = dict(arrowstyle="->", connectionstyle="arc3", color='black')
                xytxt = (
                    (sim_energy[len(sim_energy) // 2] * 0.5, sim_counts_normalized[len(sim_energy) // 2] * 1.5)
                    if source == 'Sr90' else
                    (sim_energy[len(sim_energy) // 2] * 0.1, sim_counts_normalized[len(sim_energy) // 2] * 0.003)
                )

                ax_compare.annotate(
                    f'{chi2_text}\n'
                    f'δ* (χ²/ν = 1) = {100*delta_star:.0f} %\n'
                    f'{ks_text}\n{w_text}',
                    xy=(sim_energy[len(sim_energy) // 2], sim_counts_normalized[len(sim_energy) // 2]),
                    xytext=xytxt,
                    arrowprops=arrow_props,
                    fontsize=font_size - 4,
                    bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="gray", alpha=0.8)
                )

            # Print results to console
            print("\nCDF & Wasserstein metrics:")
            print(f"{ks_text}")
            print(f"{w_text}")

            # Write to the results file
            with open(f"{dirfile}/{source}_chi_square_results.txt", "a", encoding="utf-8") as f:
                f.write("\nAdditional statistical metrics:\n")
                f.write(f"- {ks_text}\n")
                f.write(f"- {w_text}\n")

            print(f"Cumulative distribution plot saved as: {dirfile}/{source}_cumulative_distribution_comparison.png")

        except Exception as e:
            print(f"Error during statistical tests: {e}")
            print(f"Debug info: {valid_mask.shape}, {np.sum(valid_mask)}")

    # Guardar y mostrar la figura
    fig_compare.tight_layout()
    plt.savefig(f"{dirfile}/{source}_electron_spectrum_comparison_normalized.png", dpi=150)
    plt.savefig(f"{dirfile}/{source}_electron_spectrum_comparison_normalized.pdf", dpi=150)
    plt.show()

    print(f"Gráfico de comparación guardado como: {dirfile}/{source}_electron_spectrum_comparison_normalized.png")



# Create plot showing the cumulative distributions for visual comparison
plt.figure(figsize=(15, 6))
fig_cdf, ax_cdf = plt.subplots(figsize=(14.5, 6))

ax_cdf.plot(sorted_ref_energy, ref_cumsum, 'C3-', linewidth=2.5, label='Reference CDF')
ax_cdf.plot(sorted_ref_energy, sim_cumsum, 'C9-', linewidth=2.5, label='Simulation CDF')

# Highlight the maximum difference (max|ΔCDF|)
max_diff_idx = np.argmax(np.abs(ref_cumsum - sim_cumsum))
max_diff_x = sorted_ref_energy[max_diff_idx]
max_diff_y_ref = ref_cumsum[max_diff_idx]
max_diff_y_sim = sim_cumsum[max_diff_idx]

ax_cdf.plot([max_diff_x, max_diff_x], [max_diff_y_ref, max_diff_y_sim], 'k--',
           linewidth=2.5, label=f"max|ΔCDF| = {m['D_max']:.3f}")
ax_cdf.scatter([max_diff_x], [max_diff_y_ref], color='C3', s=80, zorder=5)
ax_cdf.scatter([max_diff_x], [max_diff_y_sim], color='C9', s=80, zorder=5)

ax_cdf.grid(True)
ax_cdf.tick_params(axis='x', labelsize=font_size-4)
ax_cdf.tick_params(axis='y', labelsize=font_size-4)

ax_cdf.set_xlabel('Energy (MeV)', fontsize=font_size-2)
ax_cdf.set_ylabel('Cumulative Distribution', fontsize=font_size-2)
ax_cdf.set_title(f'Cumulative Distribution Comparison - {source}', fontsize=font_size)
ax_cdf.legend(fontsize=font_size-4)

fig_cdf.tight_layout()
plt.savefig(f"{dirfile}/{source}_cumulative_distribution_comparison.png", dpi=150)
plt.savefig(f"{dirfile}/{source}_cumulative_distribution_comparison.pdf", dpi=150)
plt.show()

print(f"Cumulative distribution plot saved as: {dirfile}/{source}_cumulative_distribution_comparison.png")

# Optional: Create residual plot to visualize differences
plt.figure(figsize=(15, 6))
fig_resid, ax_resid = plt.subplots(figsize=(14.5, 6))

if 'interp_sim_counts' in locals() and np.sum(valid_mask) > 0:
    residuals = ref_counts_normalized[valid_mask] - interp_sim_counts[valid_mask]
    residuals_energy = ref_energy[valid_mask]

    # Calculate residual statistics
    mean_resid = np.mean(residuals)
    std_resid = np.std(residuals)
    rms_resid = np.sqrt(np.mean(residuals ** 2))  # Root Mean Square of residuals
    stats_text = f"Mean = {mean_resid:.2e}\nStd = {std_resid:.2e}\nRMS = {rms_resid:.2e}"

    # Plot residuals
    ax_resid.scatter(residuals_energy, residuals, color='C5', alpha=0.7)
    ax_resid.axhline(y=0, color='k', linestyle='-', alpha=0.3)

    # Add trend line for residuals
    if len(residuals) > 1:
        coeffs = np.polyfit(residuals_energy, residuals, 1)
        poly = np.poly1d(coeffs)
        x_trend = np.linspace(min(residuals_energy), max(residuals_energy), 100)
        ax_resid.plot(x_trend, poly(x_trend), 'r--', linewidth=1.5,
                      label=f'Trend: {coeffs[0]:.2e}x + {coeffs[1]:.2e}\n{stats_text}')
        ax_resid.legend(fontsize=font_size - 6)

    ax_resid.grid(True)
    ax_resid.tick_params(axis='x', labelsize=font_size - 4)
    ax_resid.tick_params(axis='y', labelsize=font_size - 4)
    ax_resid.set_xlabel('Energy (MeV)', fontsize=font_size - 4)
    ax_resid.set_ylabel('Residual\n(Reference - Simulation)', fontsize=font_size - 4)
    ax_resid.set_title(f'Normalized Residuals - {source}', fontsize=font_size - 2)

    # Optional: Add lines for ±1σ and ±2σ
    ax_resid.axhline(y=std_resid, color='g', linestyle='--', alpha=0.5, label='+1σ')
    ax_resid.axhline(y=-std_resid, color='g', linestyle='--', alpha=0.5, label='-1σ')
    ax_resid.axhline(y=2*std_resid, color='y', linestyle=':', alpha=0.5, label='+2σ')
    ax_resid.axhline(y=-2*std_resid, color='y', linestyle=':', alpha=0.5, label='-2σ')

    fig_resid.tight_layout()
    plt.savefig(f"{dirfile}/{source}_electron_spectrum_residuals_normalized.png", dpi=150)
    plt.savefig(f"{dirfile}/{source}_electron_spectrum_residuals_normalized.pdf", dpi=150)
    plt.show()

    print(f"Residual plot saved as: {dirfile}/{source}_electron_spectrum_residuals_normalized.png")

# Create correlation plot to visualize data alignment
plt.figure(figsize=(10, 10))
fig_corr, ax_corr = plt.subplots(figsize=(10, 10))

ax_corr.scatter(ref_counts_normalized[valid_mask], interp_sim_counts[valid_mask],
                alpha=0.7, color='C1')

# Add reference line (perfect correlation)
max_val = max(np.max(ref_counts_normalized[valid_mask]), np.max(interp_sim_counts[valid_mask]))
min_val = min(np.min(ref_counts_normalized[valid_mask]), np.min(interp_sim_counts[valid_mask]))
ax_corr.plot([min_val, max_val], [min_val, max_val], 'k--', alpha=0.5, label='Perfect correlation')

# Annotate 1:1 line
ax_corr.annotate("1:1 line",
                 xy=(0.5 * (min_val + max_val), 0.5 * (min_val + max_val)),
                 xytext=(0.5 * (min_val + max_val) * 0.8, 0.5 * (min_val + max_val) * 1.2),
                 arrowprops=dict(arrowstyle="->", connectionstyle="arc3,rad=0.3", color='black'),
                 fontsize=font_size - 6)

ax_corr.set_xlabel('Normalized Reference Data', fontsize=font_size - 4)
ax_corr.set_ylabel('Normalized Simulation Data', fontsize=font_size - 4)
ax_corr.set_title(f'Correlation Plot - {source}', fontsize=font_size - 2)
ax_corr.legend(fontsize=font_size - 6)
ax_corr.grid(True)
ax_corr.tick_params(axis='x', labelsize=font_size-4)
ax_corr.tick_params(axis='y', labelsize=font_size-4)
# Equal aspect ratio for correlation plot
ax_corr.set_aspect('equal')

# Add text box with correlation statistics
props = dict(boxstyle='round', facecolor='white', alpha=0.7)
ax_corr.text(0.05, 0.9, f'Chi² = {chi2:.1f} / {dof} dof\n(σᵢ = √nᵢ/N, not a goodness of fit)',
             transform=ax_corr.transAxes, fontsize=font_size - 6,
             verticalalignment='top', bbox=props)

fig_corr.tight_layout()
plt.savefig(f"{dirfile}/{source}_electron_spectrum_correlation_normalized.png", dpi=150)
plt.savefig(f"{dirfile}/{source}_electron_spectrum_correlation_normalized.pdf", dpi=150)
plt.show()

print(f"Correlation plot saved as: {dirfile}/{source}_electron_spectrum_correlation_normalized.png")

# Create Q-Q plot for distribution comparison
plt.figure(figsize=(10, 10))
fig_qq, ax_qq = plt.subplots(figsize=(10, 10))

# Q-Q in ENERGY: energy at which each binned CDF reaches probability q
# (the former plot sorted the bin heights, which is not a Q-Q plot of the distributions)
q_pr, e_ref_q, e_sim_q = qq_energia(energy_valid, ref_valid, sim_valid)
ax_qq.scatter(e_ref_q, e_sim_q, alpha=0.7, color='C6')
lim = max(e_ref_q.max(), e_sim_q.max())
ax_qq.plot([0, lim], [0, lim], 'k--', alpha=0.5)

ax_qq.set_xlabel('Reference energy quantiles (MeV)', fontsize=font_size - 4)
ax_qq.set_ylabel('Simulation energy quantiles (MeV)', fontsize=font_size - 4)
ax_qq.set_title(f'Q-Q Plot - {source}', fontsize=font_size - 2)
ax_qq.grid(True)
ax_qq.tick_params(axis='x', labelsize=font_size-4)
ax_qq.tick_params(axis='y', labelsize=font_size-4)
ax_qq.set_aspect('equal')

fig_qq.tight_layout()
plt.savefig(f"{dirfile}/{source}_electron_spectrum_qq_plot.png", dpi=150)
plt.savefig(f"{dirfile}/{source}_electron_spectrum_qq_plot.pdf", dpi=150)
plt.show()

print(f"Q-Q plot saved as: {dirfile}/{source}_electron_spectrum_qq_plot.png")

# Figura: espectros + diferencia relativa por bin con la banda +-delta* (una por fuente)
if '_cmp' in globals():
    _fd = figura_diferencia(_cmp, source, f"{dirfile}/{source}_relative_difference", log_y=bool(log_y))
    print(f"Relative-difference figure saved: {dirfile}/{source}_relative_difference.png  ->", _fd)

# Generar tabla LaTeX con las métricas guardadas en RUTA_JSON (una fila por fuente: ejecutar el script para Sr90 y para Cs137)
escribe_tabla(RUTA_JSON, 'C:/dat_2025/comp_spectr1/table_spectra_metrics.tex', e_cut_keV=50.0)

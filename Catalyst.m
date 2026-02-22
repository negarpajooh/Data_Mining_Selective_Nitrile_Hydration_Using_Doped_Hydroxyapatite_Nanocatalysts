clc;
clear;
close all;
% this code was written by Mojtaba Hasanlu
% hasanlumojtaba@gmail.com
% Load data
data=xlsread('happy.xlsx');
Titles={'Ag-HAP','Co-HAP','HAP','Sr-HAP'};
%% WST Parameters Configuration
wname='sym3';          % Mother wavelet
nLevel=2;              % DWT decomposition levels
scattering_layers = 2; % Number of scattering layers
Q = 8;                 % Quality factor (octaves per filter)
%% Main Processing Loop
nt=size(data,1);
count=1;
% Preallocate storage for features
num_samples = 4;
WST_Features = cell(num_samples, 1);
DWT_Features = cell(num_samples, 1);
%%
for i=1:2:7
    tmin=min(data(:,i));
    tmax=max(data(:,i));
    t=linspace(tmin,tmax,nt);
    x=data(:,i+1);
    % DISCRETE WAVELET TRANSFORM (DWT)
    [A, D]=DWT(x,nLevel,wname);
    % Store DWT coefficients
    DwT(i).A=A;
    DwT(i).D=D;
    % CORRECT DWT RECONSTRUCTION: Full-length signal from approximation only
    [C, L]=wavedec(x,nLevel,wname);
    C_approx = C;
    for lev = 1:nLevel
        d_idx_start = sum(L(1:end-lev-1)) + 1;
        d_idx_end = sum(L(1:end-lev));
        C_approx(d_idx_start:d_idx_end) = 0;
    end
    DwT(i).reconstructed = waverec(C_approx, L, wname);
    %%
    figure(1);
    sgtitle('Discrete Wavelet Transform')
    subplot(2,2,count)
    plot(x,'b','LineWidth',1.5);
    hold on
    plot(A,'r','LineWidth',1.5);
    title([Titles{count}], 'FontSize', 12, 'FontWeight', 'bold');
    legend('Exp. Data','DWT', 'Location', 'best')
    grid minor
    xlabel('Data Points', 'FontSize', 10)
    ylabel('Intensity', 'FontSize', 10)
    box on
    % Store DWT features
    DWT_Features{count}.approximation = A;
    DWT_Features{count}.details = D;
    DWT_Features{count}.energy_A = sum(A.^2);
    DWT_Features{count}.energy_D = sum(D{1}.^2) + sum(D{2}.^2);
    DWT_Features{count}.total_energy = DWT_Features{count}.energy_A + DWT_Features{count}.energy_D;
    % FIGURE 2: DWT DETAIL COEFFICIENTS
    figure(2);
    sgtitle('Discrete Wavelet Transform')
    subplot(2,2,count)
    plot(D{1},'b','LineWidth',1.5);
    hold on
    plot(D{2},'r','LineWidth',1.5);
    title([ Titles{count}], 'FontSize', 12, 'FontWeight', 'bold');
    legend('D_1','D_2', 'Location', 'best');
    grid minor
    xlabel('Data Points', 'FontSize', 10)
    ylabel('Coefficient Value', 'FontSize', 10)
    box on
    % WAVELET SCATTERING TRANSFORM (WST)
    % Normalize signal
    x_norm = (x - mean(x)) / std(x);
    % Layer 1: First-order scattering coefficients
    [S1_coeffs, S1_energy, S1_paths] = ScatteringLayer1(x_norm, wname, Q);
    % Layer 2: Second-order scattering coefficients
    if scattering_layers >= 2
        [S2_coeffs, S2_energy, S2_paths] = ScatteringLayer2(S1_coeffs, wname, Q);
    else
        S2_coeffs = [];
        S2_energy = [];
        S2_paths = [];
    end

    % Compute Zeroth-order coefficient (averaging)
    S0 = mean(abs(x_norm));

    % Store WST features
    WST_Features{count}.S0 = S0;
    WST_Features{count}.S1_coeffs = S1_coeffs;
    WST_Features{count}.S1_energy = S1_energy;
    WST_Features{count}.S1_paths = S1_paths;
    WST_Features{count}.S2_coeffs = S2_coeffs;
    WST_Features{count}.S2_energy = S2_energy;
    WST_Features{count}.S2_paths = S2_paths;
    WST_Features{count}.sample_name = Titles{count};
    WST_Features{count}.total_S1_energy = sum(S1_energy);
    WST_Features{count}.total_S2_energy = sum(S2_energy);
    WST_Features{count}.total_WST_energy = S0 + sum(S1_energy) + sum(S2_energy);
    % CORRECT WST RECONSTRUCTION:
    % Weighted combination of scattering paths, then denormalize
    if ~isempty(S1_coeffs)
        wst_reconstructed = zeros(size(x_norm));
        for path_idx = 1:min(size(S1_coeffs, 2), 3)
            weight = S1_energy(path_idx) / sum(S1_energy);
            wst_reconstructed = wst_reconstructed + weight * S1_coeffs(:, path_idx);
        end
        WST(i).reconstructed = wst_reconstructed * std(x) + mean(x);
    else
        WST(i).reconstructed = zeros(size(x));
    end
    % FIGURE 3: WST SCATTERING ENERGY DISTRIBUTION
    figure(3);
    sgtitle('Wavelet Scattering Transform')
    subplot(2,2,count)
    if ~isempty(S2_energy)
        max_len = max(length(S1_energy), length(S2_energy));
        S1_plot = [S1_energy; zeros(max_len - length(S1_energy), 1)];
        S2_plot = [S2_energy; zeros(max_len - length(S2_energy), 1)];
        bar(1:max_len, [S1_plot, S2_plot]);
        legend('Layer 1 (S1)', 'Layer 2 (S2)', 'Location', 'best');
    else
        bar(S1_energy);
        legend('Layer 1 (S1)', 'Location', 'best');
    end
    title([Titles{count}], 'FontSize', 12, 'FontWeight', 'bold');
    xlabel('Scattering Path Index', 'FontSize', 10)
    ylabel('Energy', 'FontSize', 10)
    grid minor
    box on
    count=count+1;
end
% FIGURE 4: DWT vs WST COMPARISON
fprintf('\n========================================================================\n');
fprintf('DWT vs WST COMPARATIVE ANALYSIS\n');
fprintf('========================================================================\n\n');

comparison_table = zeros(num_samples, 4);
fprintf('%-12s | DWT Energy | WST S1 | WST S2 | WST Total\n', 'Sample');
fprintf('-------------------------------------------------------------\n');
for idx = 1:num_samples
    dwt_total = DWT_Features{idx}.total_energy;
    wst_s1 = WST_Features{idx}.total_S1_energy;
    wst_s2 = WST_Features{idx}.total_S2_energy;
    wst_total = WST_Features{idx}.total_WST_energy;

    comparison_table(idx, :) = [dwt_total, wst_s1, wst_s2, wst_total];

    fprintf('%-12s | %10.4f | %6.4f | %6.4f | %9.4f\n', ...
        Titles{idx}, dwt_total, wst_s1, wst_s2, wst_total);
end
fprintf('\n========================================================================\n');
fprintf('Analysis Complete!\n');
fprintf('========================================================================\n');
% FIGURE 7: CORRECTED COMPARISON - All in Same Physical Units
figure(7);
% Subplot 1: Original Data
subplot(131)
plot(data(:,1), data(:,2), 'Color', [0 0.7 0]);
hold on
plot(data(:,3), data(:,4), 'r');
plot(data(:,5), data(:,6), 'k');
plot(data(:,7), data(:,8), 'b');
grid minor
xlabel('2θ', 'FontSize', 11, 'FontWeight', 'bold')
ylabel('Intensity (a.u.)', 'FontSize', 11, 'FontWeight', 'bold')
box on
set(gca, 'LineWidth', 1.2)
xlim([0,4])
ylim([0,750])
title('Original', 'FontSize', 12, 'FontWeight', 'bold')
% Subplot 2: DWT Reconstructed (Same units as original)
subplot(132)
hold on
plot(data(:,1), DwT(1).reconstructed, 'Color', [0 0.5 0]);
plot(data(:,3), DwT(3).reconstructed, 'r');
plot(data(:,5), DwT(5).reconstructed, 'k');
plot(data(:,7), DwT(7).reconstructed, 'b');
grid minor
title('DWT', 'FontSize', 12, 'FontWeight', 'bold')
xlabel('2θ', 'FontSize', 11, 'FontWeight', 'bold')
ylabel('Intensity', 'FontSize', 11, 'FontWeight', 'bold')
box on
set(gca, 'LineWidth', 1.2)
xlim([0,1.1])  % Your deliberate xlim
% Subplot 3: WST Reconstructed (Same units as original)
subplot(133)
hold on
plot(data(:,1), WST(1).reconstructed, 'Color', [0 0.5 0]);
plot(data(:,3), WST(3).reconstructed, 'r');
plot(data(:,5), WST(5).reconstructed, 'k');
plot(data(:,7), WST(7).reconstructed, 'b');
grid minor
title('WST', 'FontSize', 12, 'FontWeight', 'bold')
xlabel('2θ', 'FontSize', 11, 'FontWeight', 'bold')
ylabel('Intensity', 'FontSize', 11, 'FontWeight', 'bold')
box on
set(gca, 'LineWidth', 1.2)
% xlim([0,4])    % Your deliberate xlim
% ylim([0,250])  % Your deliberate ylim
%% figure 8
figure
tiledlayout(1,3,'TileSpacing','compact','Padding','compact')
% --- Subplot 1
nexttile
h1 = plot(data(:,1), data(:,2), 'Color', [0 0.7 0]); hold on
h2 = plot(data(:,3), data(:,4), 'r');
h3 = plot(data(:,5), data(:,6), 'k');
h4 = plot(data(:,7), data(:,8), 'b');
grid minor; box on
xlabel('2\theta'); ylabel('Intensity')
title('Original')
xlim([0 4]); ylim([0 750])
% --- Subplot 2
nexttile
plot(data(:,1), DwT(1).reconstructed, 'Color', [0 0.5 0]); hold on
plot(data(:,3), DwT(3).reconstructed, 'r');
plot(data(:,5), DwT(5).reconstructed, 'k');
plot(data(:,7), DwT(7).reconstructed, 'b');
grid minor; box on
xlabel('2\theta'); ylabel('Intensity')
title('DWT')
xlim([0 1.1])
ylim([0,760])
% --- Subplot 3
nexttile
plot(data(:,1), WST(1).reconstructed, 'Color', [0 0.5 0]); hold on
plot(data(:,3), WST(3).reconstructed, 'r');
plot(data(:,5), WST(5).reconstructed, 'k');
plot(data(:,7), WST(7).reconstructed, 'b');
grid minor; box on
xlim([0 4])
title('WST')
xlabel('2\theta'); ylabel('Intensity')
% --- Global legend
lgd = legend([h1 h2 h3 h4], ...
    {'Ag-HAP','Co-HAP','HAP','Sr-HAP'}, ...
    'Orientation','horizontal');
lgd.Layout.Tile = 'north';
% xlim([0,4])    % Your deliberate xlim
% ylim([0,250])  % Your deliberate ylim
%% dwt
function [A, D]=DWT(x,nLevel,wname)
[C, L]=wavedec(x,nLevel,wname);
A=appcoef(C,L,wname,nLevel);
D=cell(nLevel,1);
for i=1:nLevel
    D{i}=detcoef(C,L,i);
end
end
%% scaterring layer 1
function [S1_coeffs, S1_energy, S1_paths] = ScatteringLayer1(x, wname, Q)
N = length(x);
num_scales = min(Q, floor(log2(N)) - 1);
S1_coeffs = [];
S1_energy = [];
S1_paths = {};
for j = 1:num_scales
    level = min(j, 10);
    try
        [C, L] = wavedec(x, level, wname);
        d_j = detcoef(C, L, level);
        U_j = abs(d_j);
        U_j_pooled = resample(U_j, length(x), length(U_j));
        S1_coeffs = [S1_coeffs, U_j_pooled];
        energy_j = sum(U_j.^2) / length(U_j);
        S1_energy = [S1_energy; energy_j];
        S1_paths{end+1} = sprintf('Scale_%d', j);
    catch
        continue;
    end
end
end
%% scattering layer
function [S2_coeffs, S2_energy, S2_paths] = ScatteringLayer2(S1_coeffs, wname, Q)
num_paths = size(S1_coeffs, 2);
num_scales = min(Q, 6);
S2_coeffs = [];
S2_energy = [];
S2_paths = {};
for p = 1:num_paths
    U1 = S1_coeffs(:, p);
    for j = 1:num_scales
        level = min(j, 6);
        try
            [C, L] = wavedec(U1, level, wname);
            d_j = detcoef(C, L, level);
            U_j = abs(d_j);
            U_j_pooled = resample(U_j, size(S1_coeffs, 1), length(U_j));
            S2_coeffs = [S2_coeffs, U_j_pooled];
            energy_j = sum(U_j.^2) / length(U_j);
            S2_energy = [S2_energy; energy_j];
            S2_paths{end+1} = sprintf('P%d_Scale_%d', p, j);
        catch
            continue;
        end
    end
end
end
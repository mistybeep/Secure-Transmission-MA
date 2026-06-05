clc;
clearvars;
close all;
sigma2 = 1;
c = 3*1e8;
f0 = 3*1e9;
lambda = c/f0;
N = 16;
M = 9;
K = 2;
R = 2;
Pt = 10^(20/10) * 1e-3;
p = 10^(30/10) * 1e-3;
MP = 8;

addpath("utils\");
addpath("data\");

DeltaJam = 4;
DeltaEve = 4;
Q1 = 10;
Q2 = 10;

n_samples = 100;
n_iter = 10;
rhoSizeList = 2:7;
rho_len = length(rhoSizeList);

rhoSize = 3;
Max_L = 1;
if exist('dataset2.mat', 'file')
    load('dataset2.mat', 'dataset2');
end
load('Xi.mat', 'XiEve', 'XiJam', 'XiUser');
rng(2026)
tPos = GenCoord(rhoSize, N, 1);
tPosforCont = tPos * lambda;
tPos = GenUPA(N, lambda);
rPos = GenCoord(rhoSize, M, 1);
rPosforCont = rPos * lambda;
rPos = GenUPA(M, lambda);
v = randn(M, 1) + 1j*randn(M, 1);
w = randn(N, 1) + 1j*randn(N, 1);
w = sqrt(Pt) * w / norm(w, 'fro');
rate_prop_disc = zeros(n_iter + 1, rho_len, n_samples);
rate_prop_cont = zeros(n_iter + 1, rho_len, n_samples);
rate_prop_fpa = zeros(n_iter + 1, rho_len, n_samples);
rate_prop_rpa = zeros(n_iter + 1, rho_len, n_samples);

for rho_idx = 1 : rho_len
    fprintf("Size No.%d starts.\n", rho_idx);
    rhoSize = rhoSizeList(rho_idx);
    parfor jj = 1 : n_samples
        fprintf("========= Sample No.%d starts. =========\n", jj);
        disc = optim_disc(dataset2(jj), Pt, N, M, MP, R, K, Q1, Q2, ...
                          DeltaJam, DeltaEve, XiUser(:, jj), XiJam(:, :, jj), XiEve(:, :, jj), ...
                          tPos, rPos, v, w, rhoSize, lambda, p, sigma2);
        [rate_prop_disc(:, rho_idx, jj), w_disc, v_disc, tPos_disc, rPos_disc] = disc.runopt();

        cont = optim_cont(dataset2(jj), Pt, N, M, MP, R, K, Q1, Q2, ...
                          DeltaJam, DeltaEve, XiUser(:, jj), XiJam(:, :, jj), XiEve(:, :, jj), ...
                          tPosforCont, rPosforCont, v, w, rhoSize, lambda, p, sigma2);

        [rate_prop_cont(:, rho_idx, jj), w_cont, v_cont, tPos_cont, rPos_cont] = cont.runopt();

        [rate_prop_fpa(:, rho_idx, jj), w_fpa, v_fpa, tPos_fpa, rPos_fpa] = baseline.optim_overall(dataset2(jj), Pt, N, M, MP, R, K, Q1, Q2, ...
                                                 DeltaJam, DeltaEve, XiUser(:, jj), XiJam(:, :, jj), XiEve(:, :, jj), ...
                                                 tPos, rPos, v, w, rhoSize, lambda, p, sigma2, 'none');
        [rate_prop_rpa(:, rho_idx, jj), ~, ~, ~, ~] = baseline.optim_overall(dataset2(jj), Pt, N, M, MP, R, K, Q1, Q2, ...
                                                 DeltaJam, DeltaEve, XiUser(:, jj), XiJam(:, :, jj), XiEve(:, :, jj), ...
                                                 tPos, rPos, v, w, rhoSize, lambda, p, sigma2, 'rpa');
    end
end
avg_rate_disc = squeeze(mean(rate_prop_disc, 3));
avg_rate_cont = squeeze(mean(rate_prop_cont, 3));
avg_rate_fpa = squeeze(mean(rate_prop_fpa, 3));
avg_rate_rpa = squeeze(mean(rate_prop_rpa, 3));
save("Size.mat", "avg_rate_rpa","avg_rate_fpa","avg_rate_cont","avg_rate_disc");
colors = [
    117 56 130;
    226 168 37;
    4 83 142;
    177 17 108;
    218 89 31;
    124 165 62;
] / 255;
size = 2:1:7;
fontsize = 12;
figure('Position', [100, 100, 500, 400]);
hold on;
h(1) = plot(size, avg_rate_disc(end,:), '-o', 'Color', colors(1,:), ...
     'MarkerFaceColor', 'white', 'MarkerEdgeColor', colors(1,:), ...
     'MarkerSize', 7, 'LineWidth', 1.4);
h(2) = plot(size, avg_rate_cont(end,:), '-s', 'Color', colors(2,:), ...
     'MarkerFaceColor', 'white', 'MarkerEdgeColor', colors(2,:), ...
     'MarkerSize', 8, 'LineWidth', 1.4);
h(3) = plot(size, avg_rate_fpa(end,:), '-d', 'Color', colors(3,:), ...
     'MarkerFaceColor', 'white', 'MarkerEdgeColor', colors(3,:), ...
     'MarkerSize', 7, 'LineWidth', 1.4);
h(4) = plot(size, avg_rate_rpa(end,:), '-v', 'Color', colors(4,:), ...
     'MarkerFaceColor', 'white', 'MarkerEdgeColor', colors(4,:), ...
     'MarkerSize', 7, 'LineWidth', 1.4);
xlabel('Normalized Region Size, $A/\lambda$', 'Interpreter', 'latex', ...
       'FontSize', fontsize, 'FontName', 'Times New Roman');
ylabel('Achievable Secrecy Rate (bps/Hz)', 'FontSize', fontsize, ...
       'FontName', 'Times New Roman');
xlim([1.9, 7.1]);
ylim([2.8, 9.2]);
grid on;
set(gca, 'GridLineStyle', '-', 'GridAlpha', 0.2, 'Box', 'on');
xticks(2:1:7);
yticks(3:1:9);
set(gca, 'FontSize', fontsize, 'FontName', 'Times New Roman');
h_leg = [h(1), h(2), h(3), h(4)]; 
labels = {'Prop.', 'AO', 'FPA', 'RPA'};

legend(h_leg, labels, ...
       'Location', 'best', ...
       'Box', 'on', ...
       'EdgeColor', 'black', ...
       'FontSize', fontsize);

set(gcf, 'Color', 'white');
set(gcf, 'Renderer', 'painters'); 
exportgraphics(gcf, 'Size.pdf', ...
    'ContentType', 'vector');
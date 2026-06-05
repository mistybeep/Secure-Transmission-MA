clear all;
close all;

rng(42);

K = 2;
R = 2;
L = 8;
% sigma = sqrt(1e-10);
if exist('dataset.mat', 'file')
    load('dataset.mat', 'dataset');
end
load('Sigma.mat');
sigma = sqrt(1e-10);
rho = - 30;
alpha = 2.6;
XiEve = zeros(L, K, 100);
XiJam = zeros(L, R, 100);
XiUser = zeros(L, 100);
for i = 1 : 100
    XiUser(:, i) = GenXi(L, rho, alpha, dataset.BS_User, sigma);
    for k = 1:K
        fieldName = sprintf('BS_Eve%d', k);
        XiEve(:, k, i) = GenXi(L, rho, alpha, dataset.(fieldName), sigma);
    end
    for r = 1 : R
        fieldName = sprintf('J%d_User', r);
        XiJam(:, r, i) = GenXi(L, rho, alpha, dataset.(fieldName), sigma);
        % XiJam(:, r, i) = diag(Sigma2_TEST(:, :, 1, r, i));
    end
end
save 'Xi.mat' XiUser XiEve XiJam
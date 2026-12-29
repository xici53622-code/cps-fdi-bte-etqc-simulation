%% ============================================================
%% 实验1：探究 s_BTE 强度对系统性能的影响（修正版 - 基于基准函数）
%% ============================================================
clear; clc; close all;

%% ======================== 1. 基础参数配置 ========================
N   = 4;
Mi  = 2.0;   Ci  = 1.0;   Gi  = 6.0;   C_b = 3.0;

b_vec = [1; 0; 0; 0];
A_mat = zeros(N);
A_mat(2,1) = 1;
A_mat(3,1) = 1;
A_mat(4,2) = 1;
A_mat(4,3) = 1;
in_deg = sum(A_mat, 2);
l_bi   = in_deg + b_vec;

kr_atk = 0.5;
k_atk  = [0.3; 0.2; 0.8; 0.8];
a_atk  = 0.5;

lam1 = 1.0;   lam2 = 3.0;
mu1  = 2.5;   mu2  = 2.5;
bet1 = 0.1;   bet2 = 0.5;
sig1 = 0.05;  p1_ad = 0.05;
sig2 = 0.02;  p2_ad = 0.02;
r_exp = 3/5;
eps_z = 0.1;
rho_z = 0.5*(3 - r_exp)*eps_z^(r_exp - 1);
lc_z  = 0.5*(r_exp - 1)*eps_z^(r_exp - 3);

delta  = 2.0;
ups    = 2.0;
gam    = 0.5*delta + ups;
tau_et = 0.1;

n_rbf    = 15;
sig_rbf  = 1.0;
rbf_ctrs = linspace(-C_b, C_b, n_rbf);

dt    = 0.001;
T_end = 60.0;
t_vec = (0 : dt : T_end - dt)';
Nt    = length(t_vec);

%% ======================== 2. 实验参数设置 ========================
s_BTE_multipliers = [0.25, 0.5, 1.0, 2.0, 3.0];   % 安全上限为3.0
num_exp = length(s_BTE_multipliers);

Results = struct();
Results.multipliers = s_BTE_multipliers;
Results.max_output = zeros(N, num_exp);
Results.RMSE = zeros(N, num_exp);
Results.trigger_counts = zeros(N, num_exp);

%% ======================== 3. 循环运行 ========================
for idx = 1:num_exp
    mult = s_BTE_multipliers(idx);
    s_BTE_base_current = (1/5) * mult;
    
    fprintf('\n========================================\n');
    fprintf('运行实验 1-%d: s_BTE 倍数 = %.2f\n', idx, mult);
    fprintf('========================================\n');
    
    % 调用修正后的仿真函数（基于基准 run_sim）
    [Y_bte, Yr_t, ~, ~, ~, Ev_bte] = run_sim_exp1_fixed( ...
        true, t_vec, dt, Nt, N, Mi, Ci, Gi, C_b, ...
        b_vec, A_mat, l_bi, kr_atk, k_atk, a_atk, ...
        lam1, lam2, mu1, mu2, bet1, bet2, sig1, p1_ad, sig2, p2_ad, ...
        s_BTE_base_current, r_exp, eps_z, rho_z, lc_z, delta, ups, gam, tau_et, ...
        n_rbf, sig_rbf, rbf_ctrs);
    
    for i = 1:N
        Results.max_output(i, idx) = max(abs(Y_bte(:, i)));
        steady_idx = find(t_vec >= 30);
        tracking_error = Y_bte(steady_idx, i) - Yr_t(steady_idx);
        Results.RMSE(i, idx) = sqrt(mean(tracking_error.^2));
        Results.trigger_counts(i, idx) = length(Ev_bte{i});
    end
end

%% ======================== 4. 保存结果 ========================
save('Exp1_Results.mat', 'Results');

T = table(s_BTE_multipliers', ...
    Results.max_output(1,:)', Results.max_output(2,:)', Results.max_output(3,:)', Results.max_output(4,:)', ...
    Results.RMSE(1,:)', Results.RMSE(2,:)', Results.RMSE(3,:)', Results.RMSE(4,:)', ...
    Results.trigger_counts(1,:)', Results.trigger_counts(2,:)', Results.trigger_counts(3,:)', Results.trigger_counts(4,:)', ...
    'VariableNames', {'sBTE_multiplier', 'Max_y1', 'Max_y2', 'Max_y3', 'Max_y4', ...
    'RMSE_y1', 'RMSE_y2', 'RMSE_y3', 'RMSE_y4', ...
    'Trig1', 'Trig2', 'Trig3', 'Trig4'});
writetable(T, 'Exp1_Data.xlsx');

fprintf('\n实验1完成，数据已保存。\n');

%% ======================== 5. 绘图 ========================
% 使用简单绘图，不依赖外部函数
figure('Name', 'Exp1_sBTE_Effect', 'Position', [100, 100, 800, 500]);
colors = [0.08,0.40,0.75; 0.90,0.32,0.00; 0.18,0.49,0.20; 0.48,0.11,0.65];

mult = Results.multipliers;
max_y = Results.max_output;
rmse = Results.RMSE;

% 左Y轴：输出峰值
yyaxis left;
for i = 1:4
    plot(mult, max_y(i,:), 'o-', 'Color', colors(i,:), 'LineWidth', 1.5, 'MarkerSize', 8);
    hold on;
end
ylabel('子系统输出最大绝对值');
ylim([0.5, 3.5]);
yline(3.0, 'r--', 'LineWidth', 1.5);
text(mult(1), 3.1, '约束边界 C=3', 'Color', 'r', 'FontSize', 10);

% 右Y轴：跟踪RMSE
yyaxis right;
for i = 1:4
    plot(mult, rmse(i,:), 's--', 'Color', colors(i,:), 'LineWidth', 1.5, 'MarkerSize', 8);
end
ylabel('跟踪RMSE');

xlabel('s_{BTE} 倍数系数');
title('图4.2 屏障权重 s_{BTE} 对输出约束与跟踪精度的影响');
legend('y1 峰值', 'y2 峰值', 'y3 峰值', 'y4 峰值', ...
       'y1 RMSE', 'y2 RMSE', 'y3 RMSE', 'y4 RMSE', ...
       'Location', 'eastoutside');
grid on;
set(gca, 'GridAlpha', 0.2, 'GridLineStyle', ':');

print('Exp1_sBTE_Effect', '-dpng', '-r300');
fprintf('图表已保存为 Exp1_sBTE_Effect.png\n');
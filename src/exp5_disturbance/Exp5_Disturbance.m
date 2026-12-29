%% ============================================================
%% 实验5：外部扰动鲁棒性分析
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
s_BTE_base = 1/5;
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

%% ======================== 2. 扰动参数设置 ========================
disturb_amp = [0.0, 0.5, 1.0];   % 扰动幅值
omega_d = 2.0;                   % 扰动频率
num_exp = length(disturb_amp);

max_output   = zeros(N, num_exp);
RMSE         = zeros(N, num_exp);
trigger_counts = zeros(N, num_exp);

fprintf('============================================================\n');
fprintf('  实验5：外部扰动鲁棒性（独立版）\n');
fprintf('  每组仿真预计耗时 60~90 秒，总耗时约 4~5 分钟\n');
fprintf('============================================================\n\n');

%% ======================== 3. 循环运行 ========================
for idx = 1:num_exp
    A_d = disturb_amp(idx);
    
    fprintf('\n========================================\n');
    fprintf('运行实验 5-%d: 扰动幅值 A_d = %.1f\n', idx, A_d);
    fprintf('开始时间: %s\n', datestr(now,'HH:MM:SS'));
    fprintf('========================================\n');
    
    tic;
    
    use_BTE = true;
    
    x          = zeros(N, 2);
    x(1, 1)    = 0.2;
    x(2, 1)    = 0.3;
    x(3, 1)    = 0.0;
    x(4, 1)    = 0.0;
    x(:, 2)    = zeros(N, 1);
    
    theta      = zeros(N, 2);
    w_bar      = zeros(N, 1);
    
    Y_bte      = zeros(Nt, N);
    Yr_t       = zeros(Nt, 1);
    
    Ev_bte     = cell(N, 1);
    ev_cnt     = zeros(N, 1);
    for i = 1:N
        Ev_bte{i} = zeros(1, ceil(Nt / 10));
    end
    
    for k = 1:Nt
        tk = t_vec(k);
        
        yr_t     = 2*sin(0.6*tk) + 1.2*sin(0.3*tk);
        yr_false = yr_t + fdi_inject_local(yr_t, kr_atk, a_atk, C_b);
        
        y_false  = zeros(N, 1);
        for i = 1:N
            y_false(i) = x(i,1) + fdi_inject_local(x(i,1), k_atk(i), a_atk, C_b);
        end
        
        Y_bte(k,:) = x(:,1)';
        Yr_t(k)    = yr_t;
        
        u_ctrl = zeros(N, 1);
        
        for i = 1:N
            yi  = x(i, 1);
            yi2 = x(i, 2);
            lbi = l_bi(i);
            
            e_i = b_vec(i) * (yi - yr_false);
            for j = 1:N
                e_i = e_i + A_mat(i,j) * (yi - y_false(j));
            end
            
            if i == 4
                lam1_i = lam1 * 2.0;
                mu1_i  = mu1 * 2.0;
                s_BTE_i = 0.8;
            else
                lam1_i = lam1;
                mu1_i  = mu1;
                s_BTE_i = s_BTE_base;
            end
            
            if use_BTE
                z1 = e_i + s_BTE_i * phi_barrier_local(yi, C_b);
            else
                z1 = e_i;
            end
            
            ps1    = rbf_norm_sq_local(yi, rbf_ctrs, sig_rbf);
            alpha1 = -(1/lbi) * ( (lam1_i+1)*z1 ...
                                + mu1_i*zeta_fn_local(z1, r_exp, eps_z, rho_z, lc_z) ...
                                + theta(i,1)/(2*bet1^2)*ps1*z1 );
            
            z2  = yi2 - alpha1;
            ps2 = rbf_norm_sq_local(yi2, rbf_ctrs, sig_rbf);
            
            etqc = gam^2 * z2 / (gam*abs(z2) + tau_et);
            w_i  = -(lam2+1)*z2 ...
                   - mu2*zeta_fn_local(z2, r_exp, eps_z, rho_z, lc_z) ...
                   - theta(i,2)/(2*bet2^2)*ps2*z2 ...
                   - lbi*z1 - etqc;
            
            if abs(w_bar(i) - w_i) >= ups
                w_bar(i) = w_i;
                ev_cnt(i) = ev_cnt(i) + 1;
                Ev_bte{i}(ev_cnt(i)) = tk;
            end
            
            u_ctrl(i) = floor(w_bar(i)/delta + 0.5) * delta;
            
            sg1 = sign(theta(i,1) + 1e-15);
            sg2 = sign(theta(i,2) + 1e-15);
            
            dth1 = 1/(2*bet1^2)*ps1*z1^2 - sig1*theta(i,1) - p1_ad*abs(theta(i,1))^r_exp*sg1;
            dth2 = 1/(2*bet2^2)*ps2*z2^2 - sig2*theta(i,2) - p2_ad*abs(theta(i,2))^r_exp*sg2;
            
            theta(i,1) = max(0, theta(i,1) + dth1*dt);
            theta(i,2) = max(0, theta(i,2) + dth2*dt);
        end
        
        % 状态更新（加入扰动）
        d_t = A_d * sin(omega_d * tk);   % 当前时刻扰动
        for i = 1:N
            f2 = (-Ci*x(i,2) - Gi*sin(x(i,1))) / Mi;
            x(i,1) = x(i,1) + dt*x(i,2);
            x(i,2) = x(i,2) + dt*(f2 + u_ctrl(i) + d_t);  % 扰动加在这里
        end
    end
    
    for i = 1:N
        Ev_bte{i} = Ev_bte{i}(1 : ev_cnt(i));
    end
    
    elapsed = toc;
    fprintf('本组仿真耗时: %.2f 秒\n', elapsed);
    
    % 记录数据
    for i = 1:N
        max_output(i, idx) = max(abs(Y_bte(:, i)));
        steady_idx = find(t_vec >= 30);
        tracking_error = Y_bte(steady_idx, i) - Yr_t(steady_idx);
        RMSE(i, idx) = sqrt(mean(tracking_error.^2));
        trigger_counts(i, idx) = length(Ev_bte{i});
    end
end

%% ======================== 4. 保存结果 ========================
Results.disturb_amp = disturb_amp;
Results.max_output = max_output;
Results.RMSE = RMSE;
Results.trigger_counts = trigger_counts;
save('Exp5_Results_Standalone.mat', 'Results');

T = table(disturb_amp', max_output(1,:)', max_output(2,:)', max_output(3,:)', max_output(4,:)', ...
    RMSE(1,:)', RMSE(2,:)', RMSE(3,:)', RMSE(4,:)', ...
    trigger_counts(1,:)', trigger_counts(2,:)', trigger_counts(3,:)', trigger_counts(4,:)', ...
    'VariableNames', {'A_d', 'Max_y1', 'Max_y2', 'Max_y3', 'Max_y4', ...
    'RMSE_y1', 'RMSE_y2', 'RMSE_y3', 'RMSE_y4', ...
    'Trig1', 'Trig2', 'Trig3', 'Trig4'});
writetable(T, 'Exp5_Data_Standalone.xlsx');

fprintf('\n========================================\n');
fprintf('实验5完成，数据已保存。\n');
fprintf('========================================\n');

%% ======================== 5. 绘图 ========================
figure('Name', 'Exp5_Disturbance_Effect', 'Position', [100, 100, 800, 500]);
colors = [0.08,0.40,0.75; 0.90,0.32,0.00; 0.18,0.49,0.20; 0.48,0.11,0.65];

% 输出峰值 vs 扰动幅值
subplot(1,2,1);
plot(disturb_amp, max_output', 'o-', 'LineWidth', 1.5, 'MarkerSize', 8);
xlabel('扰动幅值 A_d');
ylabel('输出最大绝对值');
title('扰动对输出约束的影响');
legend('y1', 'y2', 'y3', 'y4', 'Location', 'northwest');
yline(3.0, 'r--', 'LineWidth', 1.5);
grid on;

% RMSE vs 扰动幅值
subplot(1,2,2);
plot(disturb_amp, RMSE', 's--', 'LineWidth', 1.5, 'MarkerSize', 8);
xlabel('扰动幅值 A_d');
ylabel('跟踪RMSE');
title('扰动对跟踪精度的影响');
legend('y1', 'y2', 'y3', 'y4', 'Location', 'northwest');
grid on;

sgtitle('图4.6 外部扰动鲁棒性分析');
print('Exp5_Disturbance_Effect_Standalone', '-dpng', '-r300');
fprintf('图表已保存为 Exp5_Disturbance_Effect_Standalone.png\n');

%% ============================================================
%%  内嵌工具函数
%% ============================================================
function xi_out = fdi_inject_local(y, k_val, a_val, C_b)
    beta    = k_val * tanh(y / 0.1);
    exp_arg = min(a_val*(y^2 - C_b^2), 50.0);
    xi_out  = beta * exp(exp_arg);
end

function p = phi_barrier_local(y, C_b)
    eps_b = 1e-8;
    y_s   = max(min(y, C_b - eps_b), -(C_b - eps_b));
    p     = log((C_b + y_s) / (C_b - y_s));
end

function val = rbf_norm_sq_local(x_in, ctrs, sig)
    phi_v = exp(-((x_in - ctrs).^2) / sig^2);
    val   = phi_v * phi_v';
end

function z_out = zeta_fn_local(z, r_exp, eps_z, rho_z, lc_z)
    if abs(z) >= eps_z
        z_out = abs(z)^r_exp * sign(z);
    else
        z_out = rho_z*z + lc_z*z^3;
    end
end
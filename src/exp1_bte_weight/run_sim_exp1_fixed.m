function [Y_out, Yr_out, Yrf_out, U_out, Th_out, Ev_out] = run_sim_exp1_fixed( ...
    use_BTE, t_vec, dt, Nt, N, Mi, Ci, Gi, C_b, ...
    b_vec, A_mat, l_bi, kr_atk, k_atk, a_atk, ...
    lam1, lam2, mu1, mu2, bet1, bet2, sig1, p1_ad, sig2, p2_ad, ...
    s_BTE_base, r_exp, eps_z, rho_z, lc_z, delta, ups, gam, tau_et, ...
    n_rbf, sig_rbf, rbf_ctrs) %#ok<INUSL>

% 初始化状态（与基准完全一致）
x          = zeros(N, 2);
x(1, 1)    = 0.2;
x(2, 1)    = 0.3;
x(3, 1)    = 0.0;
x(4, 1)    = 0.0;
x(:, 2)    = zeros(N, 1);

theta      = zeros(N, 2);
w_bar      = zeros(N, 1);

Y_out      = zeros(Nt, N);
Yr_out     = zeros(Nt, 1);
Yrf_out    = zeros(Nt, 1);
U_out      = zeros(Nt, N);
Th_out     = zeros(Nt, N, 2);

Ev_out     = cell(N, 1);
ev_cnt     = zeros(N, 1);
for i = 1:N
    Ev_out{i} = zeros(1, ceil(Nt / 10));
end

for k = 1:Nt
    tk = t_vec(k);

    yr_t     = 2*sin(0.6*tk) + 1.2*sin(0.3*tk);
    yr_false = yr_t + fdi_inject(yr_t, kr_atk, a_atk, C_b);

    y_false  = zeros(N, 1);
    for i = 1:N
        y_false(i) = x(i,1) + fdi_inject(x(i,1), k_atk(i), a_atk, C_b);
    end

    Y_out(k,:)     = x(:,1)';
    Yr_out(k)      = yr_t;
    Yrf_out(k)     = yr_false;
    Th_out(k,:,1)  = theta(:,1)';
    Th_out(k,:,2)  = theta(:,2)';

    u_ctrl = zeros(N, 1);

    for i = 1:N
        yi  = x(i, 1);
        yi2 = x(i, 2);
        lbi = l_bi(i);

        e_i = b_vec(i) * (yi - yr_false);
        for j = 1:N
            e_i = e_i + A_mat(i,j) * (yi - y_false(j));
        end

        % ---- 子系统专属参数（保持与基准相同的比例）----
        if i == 4
            lam1_i = lam1 * 2.0;
            mu1_i  = mu1 * 2.0;
            s_BTE_i = s_BTE_base * 4.0;   % 子系统4的屏障权重是基值的4倍
        else
            lam1_i = lam1;
            mu1_i  = mu1;
            s_BTE_i = s_BTE_base;
        end

        if use_BTE
            z1 = e_i + s_BTE_i * phi_barrier(yi, C_b);
        else
            z1 = e_i;
        end

        ps1    = rbf_norm_sq(yi,  rbf_ctrs, sig_rbf);
        alpha1 = -(1/lbi) * ( (lam1_i+1)*z1 ...
                            + mu1_i*zeta_fn(z1, r_exp, eps_z, rho_z, lc_z) ...
                            + theta(i,1)/(2*bet1^2)*ps1*z1 );

        z2  = yi2 - alpha1;
        ps2 = rbf_norm_sq(yi2, rbf_ctrs, sig_rbf);

        etqc = gam^2 * z2 / (gam*abs(z2) + tau_et);
        w_i  = -(lam2+1)*z2 ...
               - mu2*zeta_fn(z2, r_exp, eps_z, rho_z, lc_z) ...
               - theta(i,2)/(2*bet2^2)*ps2*z2 ...
               - lbi*z1 - etqc;

        if abs(w_bar(i) - w_i) >= ups
            w_bar(i) = w_i;
            ev_cnt(i) = ev_cnt(i) + 1;
            Ev_out{i}(ev_cnt(i)) = tk;
        end

        u_ctrl(i) = floor(w_bar(i)/delta + 0.5) * delta;

        sg1 = sign(theta(i,1) + 1e-15);
        sg2 = sign(theta(i,2) + 1e-15);

        dth1 = 1/(2*bet1^2)*ps1*z1^2 - sig1*theta(i,1)   - p1_ad*abs(theta(i,1))^r_exp*sg1;
        dth2 = 1/(2*bet2^2)*ps2*z2^2 - sig2*theta(i,2)   - p2_ad*abs(theta(i,2))^r_exp*sg2;

        theta(i,1) = max(0, theta(i,1) + dth1*dt);
        theta(i,2) = max(0, theta(i,2) + dth2*dt);
    end

    U_out(k,:) = u_ctrl';

    for i = 1:N
        f2 = (-Ci*x(i,2) - Gi*sin(x(i,1))) / Mi;
        x(i,1) = x(i,1) + dt*x(i,2);
        x(i,2) = x(i,2) + dt*(f2 + u_ctrl(i));
    end
end

for i = 1:N
    Ev_out{i} = Ev_out{i}(1 : ev_cnt(i));
end
end

%% ======================== 工具函数（与基准完全一致） ========================
function xi_out = fdi_inject(y, k_val, a_val, C_b)
    beta    = k_val * tanh(y / 0.1);
    exp_arg = min(a_val*(y^2 - C_b^2), 50.0);
    xi_out  = beta * exp(exp_arg);
end

function p = phi_barrier(y, C_b)
    eps_b = 1e-8;
    y_s   = max(min(y, C_b - eps_b), -(C_b - eps_b));
    p     = log((C_b + y_s) / (C_b - y_s));
end

function val = rbf_norm_sq(x_in, ctrs, sig)
    phi_v = exp(-((x_in - ctrs).^2) / sig^2);
    val   = phi_v * phi_v';
end

function z_out = zeta_fn(z, r_exp, eps_z, rho_z, lc_z)
    if abs(z) >= eps_z
        z_out = abs(z)^r_exp * sign(z);
    else
        z_out = rho_z*z + lc_z*z^3;
    end
end
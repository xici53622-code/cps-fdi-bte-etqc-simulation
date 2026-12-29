%% ============================================================
%% 实验3：FDI攻击强度鲁棒性分析（独立版 + 误差范数图）
%% ============================================================
clear; clc; close all;

set(0, 'defaultAxesColor', 'white');
set(0, 'defaultFigureColor', 'white');
set(0, 'defaultFigureInvertHardcopy', 'off');
set(0, 'defaultAxesXColor', 'k');
set(0, 'defaultAxesYColor', 'k');
set(0, 'defaultTextColor', 'k');

%% ======================== 1. 基础参数配置 ========================
N=4; Mi=2.0; Ci=1.0; Gi=6.0; C_b=3.0;
b_vec=[1;0;0;0]; A_mat=zeros(N); A_mat(2,1)=1; A_mat(3,1)=1; A_mat(4,2)=1; A_mat(4,3)=1;
in_deg=sum(A_mat,2); l_bi=in_deg+b_vec;
k_atk_base=[0.3;0.2;0.8;0.8]; kr_atk_base=0.5; a_atk=0.5;
lam1=1.0; lam2=3.0; mu1=2.5; mu2=2.5; bet1=0.1; bet2=0.5; sig1=0.05; p1_ad=0.05; sig2=0.02; p2_ad=0.02; s_BTE_base=1/5;
r_exp=3/5; eps_z=0.1; rho_z=0.5*(3-r_exp)*eps_z^(r_exp-1); lc_z=0.5*(r_exp-1)*eps_z^(r_exp-3);
delta=2.0; ups=2.0; gam=0.5*delta+ups; tau_et=0.1;
n_rbf=15; sig_rbf=1.0; rbf_ctrs=linspace(-C_b,C_b,n_rbf);
dt=0.001; T_end=60; t_vec=(0:dt:T_end-dt)'; Nt=length(t_vec);

%% ======================== 2. 实验参数 ========================
att_mult=[0.2,0.5,1.0,1.5,2.0]; num_exp=length(att_mult);
max_output_BTE=zeros(N,num_exp); max_output_CVN=zeros(N,num_exp);
err_norm_BTE=cell(num_exp,1); err_norm_CVN=cell(num_exp,1);
fprintf('实验3：攻击强度鲁棒性\n');

%% ======================== 3. 循环仿真 ========================
for idx=1:num_exp
    mult=att_mult(idx); k_atk_current=k_atk_base*mult; kr_atk_current=kr_atk_base*mult;
    fprintf('运行 3-%d: att=%.1f\n', idx, mult);
    % BTE
    tic; use_BTE=true; x=zeros(N,2); x(1,1)=0.2; x(2,1)=0.3; x(:,2)=0;
    theta=zeros(N,2); w_bar=zeros(N,1); Y_bte=zeros(Nt,N); Yr_t=zeros(Nt,1); Ev_bte=cell(N,1); ev_cnt=zeros(N,1);
    for i=1:N, Ev_bte{i}=zeros(1,ceil(Nt/10)); end
    for k=1:Nt
        tk=t_vec(k); yr_t=2*sin(0.6*tk)+1.2*sin(0.3*tk);
        yr_false=yr_t+fdi_inject_local(yr_t,kr_atk_current,a_atk,C_b);
        y_false=zeros(N,1); for i=1:N, y_false(i)=x(i,1)+fdi_inject_local(x(i,1),k_atk_current(i),a_atk,C_b); end
        Y_bte(k,:)=x(:,1)'; Yr_t(k)=yr_t; u_ctrl=zeros(N,1);
        for i=1:N
            yi=x(i,1); yi2=x(i,2); lbi=l_bi(i);
            e_i=b_vec(i)*(yi-yr_false); for j=1:N, e_i=e_i+A_mat(i,j)*(yi-y_false(j)); end
            if i==4, lam1_i=lam1*2; mu1_i=mu1*2; s_BTE_i=0.8; else, lam1_i=lam1; mu1_i=mu1; s_BTE_i=s_BTE_base; end
            z1=e_i+s_BTE_i*phi_barrier_local(yi,C_b); ps1=rbf_norm_sq_local(yi,rbf_ctrs,sig_rbf);
            alpha1=-(1/lbi)*((lam1_i+1)*z1+mu1_i*zeta_fn_local(z1,r_exp,eps_z,rho_z,lc_z)+theta(i,1)/(2*bet1^2)*ps1*z1);
            z2=yi2-alpha1; ps2=rbf_norm_sq_local(yi2,rbf_ctrs,sig_rbf);
            etqc=gam^2*z2/(gam*abs(z2)+tau_et);
            w_i=-(lam2+1)*z2-mu2*zeta_fn_local(z2,r_exp,eps_z,rho_z,lc_z)-theta(i,2)/(2*bet2^2)*ps2*z2-lbi*z1-etqc;
            if abs(w_bar(i)-w_i)>=ups, w_bar(i)=w_i; ev_cnt(i)=ev_cnt(i)+1; Ev_bte{i}(ev_cnt(i))=tk; end
            u_ctrl(i)=floor(w_bar(i)/delta+0.5)*delta;
            sg1=sign(theta(i,1)+1e-15); sg2=sign(theta(i,2)+1e-15);
            dth1=1/(2*bet1^2)*ps1*z1^2-sig1*theta(i,1)-p1_ad*abs(theta(i,1))^r_exp*sg1;
            dth2=1/(2*bet2^2)*ps2*z2^2-sig2*theta(i,2)-p2_ad*abs(theta(i,2))^r_exp*sg2;
            theta(i,1)=max(0,theta(i,1)+dth1*dt); theta(i,2)=max(0,theta(i,2)+dth2*dt);
        end
        for i=1:N, f2=(-Ci*x(i,2)-Gi*sin(x(i,1)))/Mi; x(i,1)=x(i,1)+dt*x(i,2); x(i,2)=x(i,2)+dt*(f2+u_ctrl(i)); end
    end
    for i=1:N, max_output_BTE(i,idx)=max(abs(Y_bte(:,i))); end
    err_norm_BTE{idx}=sqrt(mean((Y_bte-Yr_t).^2,2)); fprintf('  BTE耗时: %.2f 秒\n', toc);
    % 传统
    tic; use_BTE=false; x=zeros(N,2); x(1,1)=0.2; x(2,1)=0.3; x(:,2)=0; theta=zeros(N,2); w_bar=zeros(N,1);
    Y_cvn=zeros(Nt,N); Yr_t_cvn=zeros(Nt,1);
    for k=1:Nt
        tk=t_vec(k); yr_t=2*sin(0.6*tk)+1.2*sin(0.3*tk);
        yr_false=yr_t+fdi_inject_local(yr_t,kr_atk_current,a_atk,C_b);
        y_false=zeros(N,1); for i=1:N, y_false(i)=x(i,1)+fdi_inject_local(x(i,1),k_atk_current(i),a_atk,C_b); end
        Y_cvn(k,:)=x(:,1)'; Yr_t_cvn(k)=yr_t; u_ctrl=zeros(N,1);
        for i=1:N
            yi=x(i,1); yi2=x(i,2); lbi=l_bi(i);
            e_i=b_vec(i)*(yi-yr_false); for j=1:N, e_i=e_i+A_mat(i,j)*(yi-y_false(j)); end
            if i==4, lam1_i=lam1*2; mu1_i=mu1*2; else, lam1_i=lam1; mu1_i=mu1; end
            z1=e_i; ps1=rbf_norm_sq_local(yi,rbf_ctrs,sig_rbf);
            alpha1=-(1/lbi)*((lam1_i+1)*z1+mu1_i*zeta_fn_local(z1,r_exp,eps_z,rho_z,lc_z)+theta(i,1)/(2*bet1^2)*ps1*z1);
            z2=yi2-alpha1; ps2=rbf_norm_sq_local(yi2,rbf_ctrs,sig_rbf);
            etqc=gam^2*z2/(gam*abs(z2)+tau_et);
            w_i=-(lam2+1)*z2-mu2*zeta_fn_local(z2,r_exp,eps_z,rho_z,lc_z)-theta(i,2)/(2*bet2^2)*ps2*z2-lbi*z1-etqc;
            if abs(w_bar(i)-w_i)>=ups, w_bar(i)=w_i; end
            u_ctrl(i)=floor(w_bar(i)/delta+0.5)*delta;
            sg1=sign(theta(i,1)+1e-15); sg2=sign(theta(i,2)+1e-15);
            dth1=1/(2*bet1^2)*ps1*z1^2-sig1*theta(i,1)-p1_ad*abs(theta(i,1))^r_exp*sg1;
            dth2=1/(2*bet2^2)*ps2*z2^2-sig2*theta(i,2)-p2_ad*abs(theta(i,2))^r_exp*sg2;
            theta(i,1)=max(0,theta(i,1)+dth1*dt); theta(i,2)=max(0,theta(i,2)+dth2*dt);
        end
        for i=1:N, f2=(-Ci*x(i,2)-Gi*sin(x(i,1)))/Mi; x(i,1)=x(i,1)+dt*x(i,2); x(i,2)=x(i,2)+dt*(f2+u_ctrl(i)); end
    end
    for i=1:N, max_output_CVN(i,idx)=min(max(abs(Y_cvn(:,i))),10); end
    err_norm_CVN{idx}=sqrt(mean((Y_cvn-Yr_t_cvn).^2,2)); fprintf('  传统耗时: %.2f 秒\n', toc);
end

save('Exp3_Results_Standalone.mat', 'att_mult','max_output_BTE','max_output_CVN','err_norm_BTE','err_norm_CVN');
writetable(table(att_mult', max_output_BTE(1,:)', max_output_BTE(2,:)', max_output_BTE(3,:)', max_output_BTE(4,:)', ...
    max_output_CVN(1,:)', max_output_CVN(2,:)', max_output_CVN(3,:)', max_output_CVN(4,:)', ...
    'VariableNames', {'Attack_mult','BTE1','BTE2','BTE3','BTE4','CVN1','CVN2','CVN3','CVN4'}), 'Exp3_Data_Standalone.xlsx');

%% ======================== 5. 绘图 ========================
figure('Name','Exp3_Attack_Robustness','Position',[100,100,800,500],'Color','white');
colors=[0.08,0.40,0.75;0.90,0.32,0.00;0.18,0.49,0.20;0.48,0.11,0.65]; hold on;
for i=1:4
    plot(att_mult,max_output_BTE(i,:),'o-','Color',colors(i,:),'LineWidth',1.5);
    plot(att_mult,max_output_CVN(i,:),'s--','Color',colors(i,:),'LineWidth',1.5);
end
yline(3.0,'r--','LineWidth',2); xlabel('FDI攻击强度倍数'); ylabel('子系统输出最大绝对值');
title('图4.4 不同攻击强度下的输出约束保持能力','Color','k');
hl=legend('BTE-y1','BTE-y2','BTE-y3','BTE-y4','传统-y1','传统-y2','传统-y3','传统-y4','Location','northwest');
set(hl,'Color','white','EdgeColor','k','TextColor','k'); grid on; ylim([0,10]);
set(gca,'GridAlpha',0.15,'GridLineStyle',':','Color','white','FontSize',11,'XColor','k','YColor','k');
print('Exp3_Attack_Robustness_Standalone','-dpng','-r300');

figure('Name','Exp3_ErrorNorm','Position',[100,100,1000,500],'Color','white');
subplot(1,2,1); hold on; grid on;
for idx=1:num_exp, plot(t_vec,err_norm_BTE{idx},'LineWidth',1.5,'DisplayName',sprintf('att=%.1f',att_mult(idx))); end
xlabel('t (s)'); ylabel('||e(t)||'); title('BTE控制器','Color','k');
hl=legend; set(hl,'Color','white','EdgeColor','k','TextColor','k'); ylim([0,3]);
set(gca,'GridAlpha',0.15,'GridLineStyle',':','Color','white','FontSize',11,'XColor','k','YColor','k');
subplot(1,2,2); hold on; grid on;
for idx=1:num_exp, plot(t_vec,err_norm_CVN{idx},'LineWidth',1.5,'DisplayName',sprintf('att=%.1f',att_mult(idx))); end
xlabel('t (s)'); ylabel('||e(t)||'); title('传统控制器','Color','k');
hl=legend; set(hl,'Color','white','EdgeColor','k','TextColor','k'); ylim([0,5]);
set(gca,'GridAlpha',0.15,'GridLineStyle',':','Color','white','FontSize',11,'XColor','k','YColor','k');
sgtitle('图4.5 平均跟踪误差范数收敛对比','Color','k');
print('Exp3_ErrorNorm','-dpng','-r300');

%% ============================================================
function xi = fdi_inject_local(y, k, a, C)
    beta=k*tanh(y/0.1); exp_arg=min(a*(y^2-C^2),50); xi=beta*exp(exp_arg);
end
function p = phi_barrier_local(y, C)
    eps=1e-8; y_s=max(min(y,C-eps),-C+eps); p=log((C+y_s)/(C-y_s));
end
function v = rbf_norm_sq_local(x, c, s)
    phi=exp(-((x-c).^2)/s^2); v=phi*phi';
end
function z = zeta_fn_local(z, r, eps, rho, lc)
    if abs(z)>=eps, z=abs(z)^r*sign(z); else, z=rho*z+lc*z^3; end
end
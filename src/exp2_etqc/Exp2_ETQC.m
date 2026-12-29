%% ============================================================
%% 实验2：ETQC参数对通信资源的影响（独立版 + 控制输入对比图）
%% ============================================================
clear; clc; close all;

set(0, 'defaultAxesColor', 'white');
set(0, 'defaultFigureColor', 'white');
set(0, 'defaultFigureInvertHardcopy', 'off');
set(0, 'defaultAxesXColor', 'k');
set(0, 'defaultAxesYColor', 'k');
set(0, 'defaultTextColor', 'k');

%% ======================== 1. 基础参数配置 ========================
N = 4; Mi = 2.0; Ci = 1.0; Gi = 6.0; C_b = 3.0;

b_vec = [1;0;0;0];
A_mat = zeros(N); A_mat(2,1)=1; A_mat(3,1)=1; A_mat(4,2)=1; A_mat(4,3)=1;
in_deg = sum(A_mat,2); l_bi = in_deg + b_vec;

kr_atk = 0.5; k_atk = [0.3;0.2;0.8;0.8]; a_atk = 0.5;
lam1=1.0; lam2=3.0; mu1=2.5; mu2=2.5; bet1=0.1; bet2=0.5;
sig1=0.05; p1_ad=0.05; sig2=0.02; p2_ad=0.02; s_BTE_base=1/5;
r_exp=3/5; eps_z=0.1; rho_z=0.5*(3-r_exp)*eps_z^(r_exp-1); lc_z=0.5*(r_exp-1)*eps_z^(r_exp-3);
delta_base=2.0; ups_base=2.0; gam_base=0.5*delta_base+ups_base; tau_et=0.1;
n_rbf=15; sig_rbf=1.0; rbf_ctrs=linspace(-C_b,C_b,n_rbf);
dt=0.001; T_end=60; t_vec=(0:dt:T_end-dt)'; Nt=length(t_vec);

%% ======================== 2. 实验参数 ========================
v_vals = [1.0, 2.0, 3.5, 5.0]; delta_vals = [1.5, 2.0, 2.5, 4.0]; num_exp = length(v_vals);
max_output=zeros(N,num_exp); RMSE=zeros(N,num_exp); trigger_counts=zeros(N,num_exp); avg_interval=zeros(N,num_exp);
U_all=cell(num_exp,1); Ev_all=cell(num_exp,1);
fprintf('实验2：ETQC参数影响\n');

%% ======================== 3. 循环仿真 ========================
for idx=1:num_exp
    v_current=v_vals(idx); delta_current=delta_vals(idx); gam_current=0.5*delta_current+v_current;
    fprintf('运行 2-%d: v=%.1f, δ=%.1f\n', idx, v_current, delta_current);
    tic;
    use_BTE=true; x=zeros(N,2); x(1,1)=0.2; x(2,1)=0.3; x(:,2)=0;
    theta=zeros(N,2); w_bar=zeros(N,1);
    Y_bte=zeros(Nt,N); Yr_t=zeros(Nt,1); U_bte=zeros(Nt,N);
    Ev_bte=cell(N,1); ev_cnt=zeros(N,1); for i=1:N, Ev_bte{i}=zeros(1,ceil(Nt/10)); end
    for k=1:Nt
        tk=t_vec(k); yr_t=2*sin(0.6*tk)+1.2*sin(0.3*tk);
        yr_false=yr_t+fdi_inject_local(yr_t,kr_atk,a_atk,C_b);
        y_false=zeros(N,1); for i=1:N, y_false(i)=x(i,1)+fdi_inject_local(x(i,1),k_atk(i),a_atk,C_b); end
        Y_bte(k,:)=x(:,1)'; Yr_t(k)=yr_t;
        u_ctrl=zeros(N,1);
        for i=1:N
            yi=x(i,1); yi2=x(i,2); lbi=l_bi(i);
            e_i=b_vec(i)*(yi-yr_false); for j=1:N, e_i=e_i+A_mat(i,j)*(yi-y_false(j)); end
            if i==4, lam1_i=lam1*2; mu1_i=mu1*2; s_BTE_i=0.8; else, lam1_i=lam1; mu1_i=mu1; s_BTE_i=s_BTE_base; end
            z1=e_i+s_BTE_i*phi_barrier_local(yi,C_b);
            ps1=rbf_norm_sq_local(yi,rbf_ctrs,sig_rbf);
            alpha1=-(1/lbi)*((lam1_i+1)*z1+mu1_i*zeta_fn_local(z1,r_exp,eps_z,rho_z,lc_z)+theta(i,1)/(2*bet1^2)*ps1*z1);
            z2=yi2-alpha1; ps2=rbf_norm_sq_local(yi2,rbf_ctrs,sig_rbf);
            etqc=gam_current^2*z2/(gam_current*abs(z2)+tau_et);
            w_i=-(lam2+1)*z2-mu2*zeta_fn_local(z2,r_exp,eps_z,rho_z,lc_z)-theta(i,2)/(2*bet2^2)*ps2*z2-lbi*z1-etqc;
            if abs(w_bar(i)-w_i)>=v_current, w_bar(i)=w_i; ev_cnt(i)=ev_cnt(i)+1; Ev_bte{i}(ev_cnt(i))=tk; end
            u_ctrl(i)=floor(w_bar(i)/delta_current+0.5)*delta_current;
            sg1=sign(theta(i,1)+1e-15); sg2=sign(theta(i,2)+1e-15);
            dth1=1/(2*bet1^2)*ps1*z1^2-sig1*theta(i,1)-p1_ad*abs(theta(i,1))^r_exp*sg1;
            dth2=1/(2*bet2^2)*ps2*z2^2-sig2*theta(i,2)-p2_ad*abs(theta(i,2))^r_exp*sg2;
            theta(i,1)=max(0,theta(i,1)+dth1*dt); theta(i,2)=max(0,theta(i,2)+dth2*dt);
        end
        U_bte(k,:)=u_ctrl';
        for i=1:N, f2=(-Ci*x(i,2)-Gi*sin(x(i,1)))/Mi; x(i,1)=x(i,1)+dt*x(i,2); x(i,2)=x(i,2)+dt*(f2+u_ctrl(i)); end
    end
    for i=1:N, Ev_bte{i}=Ev_bte{i}(1:ev_cnt(i)); end
    elapsed=toc; fprintf('耗时: %.2f 秒\n', elapsed);
    for i=1:N
        max_output(i,idx)=max(abs(Y_bte(:,i)));
        steady_idx=find(t_vec>=30); tracking_error=Y_bte(steady_idx,i)-Yr_t(steady_idx);
        RMSE(i,idx)=sqrt(mean(tracking_error.^2));
        trig_times=Ev_bte{i}; trigger_counts(i,idx)=length(trig_times);
        if length(trig_times)>1, avg_interval(i,idx)=mean(diff(trig_times))*1000; else, avg_interval(i,idx)=NaN; end
    end
    U_all{idx}=U_bte; Ev_all{idx}=Ev_bte;
end

%% ======================== 4. 保存 ========================
save('Exp2_Results_Standalone.mat', 'v_vals','delta_vals','max_output','RMSE','trigger_counts','avg_interval');
writetable(table(v_vals',delta_vals',trigger_counts(1,:)',trigger_counts(2,:)',trigger_counts(3,:)',trigger_counts(4,:)',...
    avg_interval(1,:)',avg_interval(2,:)',avg_interval(3,:)',avg_interval(4,:)',...
    max_output(1,:)',max_output(2,:)',max_output(3,:)',max_output(4,:)',RMSE(1,:)',RMSE(2,:)',RMSE(3,:)',RMSE(4,:)',...
    'VariableNames',{'v','delta','Tr1','Tr2','Tr3','Tr4','Int1','Int2','Int3','Int4','M1','M2','M3','M4','RMSE1','RMSE2','RMSE3','RMSE4'}), 'Exp2_Data_Standalone.xlsx');
fprintf('实验2数据已保存。\n');

%% ======================== 5. 绘图：触发次数与间隔 ========================
figure('Name','Exp2_ETQC_Effect','Position',[100,100,900,400],'Color','white');
subplot(1,2,1); bar(trigger_counts'); set(gca,'XTickLabel',{'精细','基准','标准','粗放'});
xlabel('参数配置 (v/δ)','Color','k'); ylabel('事件触发总次数','Color','k'); title('触发次数','Color','k');
hl=legend('子1','子2','子3','子4','Location','northwest'); set(hl,'Color','white','EdgeColor','k','TextColor','k');
grid on; set(gca,'GridAlpha',0.15,'GridLineStyle',':','Color','white','FontSize',11,'XColor','k','YColor','k');

subplot(1,2,2); plot(1:4,avg_interval','o-','LineWidth',1.5);
set(gca,'XTick',1:4,'XTickLabel',{'$v$=1.0, $\delta$=1.5','$v$=2.0, $\delta$=2.0','$v$=3.5, $\delta$=2.5','$v$=5.0, $\delta$=4.0'},'TickLabelInterpreter','latex');
xlabel('参数配置','Color','k'); ylabel('平均间隔 (ms)','Color','k'); title('平均触发间隔','Color','k');
hl=legend('子1','子2','子3','子4','Location','northwest'); set(hl,'Color','white','EdgeColor','k','TextColor','k');
grid on; set(gca,'GridAlpha',0.15,'GridLineStyle',':','Color','white','FontSize',11,'XColor','k','YColor','k');
sgtitle('图4.3 ETQC策略对通信资源的影响','Color','k');
print('Exp2_ETQC_Effect_Standalone','-dpng','-r300');

%% ======================== 6. 控制输入对比图（等大子图 + 右侧图例） ========================
figure('Name','Exp2_ControlInput','Position',[100,100,1100,700],'Color','white');
colors_cfg=lines(num_exp);
sub_labels = {'子系统1','子系统2','子系统3','子系统4'};
% 四个子图等大，左侧对齐，右侧留空放图例
ax = gobjects(1,4);
for subfig=1:4
    ax(subfig) = subplot(2,2,subfig);
    hold on; grid on;
    t_show=t_vec(t_vec<=10);
    for idx=1:num_exp
        plot(t_show, U_all{idx}(1:length(t_show),subfig),'Color',colors_cfg(idx,:),'LineWidth',1.2);
    end
    xlabel('$t$ (s)','Interpreter','latex','Color','k');
    ylabel(['$u_{' num2str(subfig) '}(t)$'],'Interpreter','latex','Color','k');
    title(sub_labels{subfig},'Color','k');
    set(gca,'GridAlpha',0.15,'GridLineStyle',':','Color','white','FontSize',11,'XColor','k','YColor','k');
end
% 统一图例放置在图窗右上角的空白区域
% 创建一个不可见的坐标区用于产生图例
axL = axes('Position',[0.78 0.75 0.18 0.15],'Visible','off');
hold(axL,'on');
for idx=1:num_exp
    plot(axL,NaN,NaN,'Color',colors_cfg(idx,:),'LineWidth',1.5);
end
hl = legend(axL, {'$v$=1.0, $\delta$=1.5','$v$=2.0, $\delta$=2.0','$v$=3.5, $\delta$=2.5','$v$=5.0, $\delta$=4.0'}, ...
    'Interpreter','latex','FontSize',9,'Location','none');
set(hl, 'Position',[0.78 0.75 0.18 0.15], 'Color','white','EdgeColor','k','TextColor','k');
sgtitle('图4.4 不同ETQC配置下各子系统控制输入对比（前10秒）','Color','k');
print('Exp2_ControlInput','-dpng','-r300');

%% ======================== 7. 触发间隔分布 ========================
figure('Name','Exp2_TriggerInterval','Position',[100,100,800,600],'Color','white');
colors_main=[0.08,0.40,0.75;0.90,0.32,0.00;0.18,0.49,0.20;0.48,0.11,0.65];
for idx=1:num_exp
    subplot(2,2,idx); ev=Ev_all{idx}{4};
    if length(ev)>1, intervals=diff(ev)*1000; stem(ev(2:end),intervals,'Color',colors_main(4,:),'MarkerSize',3); end
    xlabel('$t$ (s)','Interpreter','latex','Color','k'); ylabel('间隔 (ms)','Color','k');
    title(sprintf('$v$=%.1f, $\\delta$=%.1f',v_vals(idx),delta_vals(idx)),'Interpreter','latex','Color','k');
    xlim([0,60]); grid on; set(gca,'GridAlpha',0.15,'GridLineStyle',':','Color','white','FontSize',11,'XColor','k','YColor','k');
end
sgtitle('图4.5 子系统4事件触发间隔分布','Color','k');
print('Exp2_TriggerInterval','-dpng','-r300');

%% ============================================================
%%  内嵌工具函数
%% ============================================================
function xi_out = fdi_inject_local(y, k_val, a_val, C_b)
    beta=k_val*tanh(y/0.1); exp_arg=min(a_val*(y^2-C_b^2),50); xi_out=beta*exp(exp_arg);
end
function p = phi_barrier_local(y, C_b)
    eps_b=1e-8; y_s=max(min(y,C_b-eps_b),-C_b+eps_b); p=log((C_b+y_s)/(C_b-y_s));
end
function val = rbf_norm_sq_local(x_in, ctrs, sig)
    phi_v=exp(-((x_in-ctrs).^2)/sig^2); val=phi_v*phi_v';
end
function z_out = zeta_fn_local(z, r_exp, eps_z, rho_z, lc_z)
    if abs(z)>=eps_z, z_out=abs(z)^r_exp*sign(z); else, z_out=rho_z*z+lc_z*z^3; end
end
clc; clear all; close all;

set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');
set(groot,'DefaultAxesTickLabelInterpreter','latex');
set(groot,'DefaultAxesFontSize',21);
set(groot,'DefaultTextFontSize',21);

load('truth_data.mat');

N=60; T=2; g=9.81; beta=40000; q=1;
N_p=4000; d=4; m=2;

Phi=[1 T 0 0;0 1 0 0;0 0 1 T;0 0 0 1];
G=[0.5*T^2 0;T 0;0 0.5*T^2;0 T];
H=[1 0 0 0;0 0 1 0];

Q_d=q*[(T^3)/3 (T^2)/2 0 0;(T^2)/2 T 0 0;0 0 (T^3)/3 (T^2)/2;0 0 (T^2)/2 T];

x0=x_true(:,1);
y0_1=sqrt(x0(1)^2+x0(3)^2);
y0_2=atan2(x0(3),x0(1));
sigma_y_11=100^2; sigma_y_22=0.017^2;
sigma_d2_0=sigma_y_11*(cos(y0_2))^2+(y0_1^2)*sigma_y_22*(sin(y0_2))^2;
sigma_h2_0=sigma_y_11*(sin(y0_2))^2+(y0_1^2)*sigma_y_22*(cos(y0_2))^2;
sigma_dh_0=(sigma_y_11-y0_1^2*sigma_y_22)*sin(y0_2)*cos(y0_2);

P_0_0=[sigma_d2_0 -sigma_d2_0/T sigma_dh_0 -sigma_dh_0/T;
       -sigma_d2_0/T 2*sigma_d2_0/T^2 -sigma_dh_0/T 2*sigma_dh_0/T^2;
       sigma_dh_0 -sigma_dh_0/T sigma_h2_0 -sigma_h2_0/T;
       -sigma_dh_0/T 2*sigma_dh_0/T^2 -sigma_h2_0/T 2*sigma_h2_0/T^2];

x_est_pf  = zeros(4,N);
P_est_pf  = zeros(4,4,N);
N_eff_log = zeros(1,N);

particles = mvnrnd(x0',P_0_0,N_p)';
weights   = ones(1,N_p)/N_p;
h_opt     = (4/(N_p*(d+2)))^(1/(d+4));

t=1:N;

for k=1:N
    R_w_bar = R_w_bar_all(:,:,k);
    z_n     = z_meas(:,k);

    S_n        = H*Q_d*H' + R_w_bar;
    Sigma_n    = Q_d - Q_d*H'*(S_n\(H*Q_d));
    chol_Sigma = chol(Sigma_n,'lower');
    S_n_inv    = S_n\eye(m);
    R_inv      = R_w_bar\eye(m);
    norm_const = 1/((2*pi)^(m/2)*sqrt(det(S_n)));

    x_pred_par=zeros(d,N_p);
    for i=1:N_p
        x_pred_par(:,i)=f_dynamics(particles(:,i),T,g,beta,Phi,G);
    end

    w_tilde=zeros(1,N_p);
    for i=1:N_p
        b_n_i      = H*x_pred_par(:,i);
        innov_i    = z_n - b_n_i;
        likelihood = norm_const*exp(-0.5*innov_i'*(S_n_inv*innov_i));
        w_tilde(i) = weights(i)*likelihood;
    end

    weights = w_tilde/sum(w_tilde);
    N_eff_log(k) = 1/sum(weights.^2);

    if N_eff_log(k) < N_p/2
        idx        = systematic_resample(weights,N_p);
        x_pred_par = x_pred_par(:,idx);
        weights    = ones(1,N_p)/N_p;
        C_hat      = cov(x_pred_par');
        [L_C,flag] = chol(C_hat,'lower');
        if flag==0
            x_pred_par = x_pred_par + h_opt*L_C*randn(d,N_p);
        end
    end

    new_particles=zeros(d,N_p);
    innov_i_sum=0;
    for i=1:N_p
        b_n_i    = H*x_pred_par(:,i);
        innov_i  = z_n - b_n_i;
        a_n_i    = x_pred_par(:,i) + Sigma_n*H'*R_inv*innov_i;
        new_particles(:,i) = a_n_i + chol_Sigma*randn(d,1);
        innov_i_sum = innov_i_sum + innov_i;
    end
    innov_i_mean = innov_i_sum/N_p;
    particles = new_particles;

    x_est_pf(:,k)   = particles*weights';
    dev              = particles - x_est_pf(:,k);
    P_est_pf(:,:,k) = (dev.*weights)*dev';

    P_pred_store = cov(x_pred_par');
    spec_Ppred   = max(abs(eig(P_pred_store)));
    spec_Pest    = max(abs(eig(P_est_pf(:,:,k))));
    eN_N         = x_true(:,k+1) - x_est_pf(:,k);
    beta_N       = (eN_N'/(P_est_pf(:,:,k)))*eN_N;

    for lll=1:4
        stddev(1,lll)=sqrt(P_est_pf(lll,lll,k));
    end

    out_data(k,:)=[k,x_true(:,k+1)',x_est_pf(:,k)',innov_i_mean',spec_Ppred,spec_Pest,eN_N',stddev,beta_N];
end

formatSpec=repmat('%2.3f\t',1,22);
formatSpec=[strtrim(formatSpec),'\n'];
fileID=fopen('PF_Outdata.dat','w');
fprintf(fileID,formatSpec,out_data');
fclose all;

errors=x_true(:,2:N+1)-x_est_pf;
rmse_pos=sqrt(mean(errors(1,:).^2+errors(3,:).^2));
rmse_vel=sqrt(mean(errors(2,:).^2+errors(4,:).^2));
fprintf('SIR-PF (Optimal IS + Regularization)\n');
fprintf('  Position RMSE : %.2f m\n',rmse_pos);
fprintf('  Velocity RMSE : %.4f m/s\n',rmse_vel);

figure('Name','PF State Estimates','Color','w');
subplot(2,2,1);
plot(t,x_true(1,2:N+1),'b-'); hold on; plot(t,x_est_pf(1,:),'r--');
xlabel('Time step'); ylabel('X Position (m)'); legend('$x_{true}$','$\hat{x}_{PF}$'); grid on; title('X Position');
subplot(2,2,2);
plot(t,x_true(2,2:N+1),'b-'); hold on; plot(t,x_est_pf(2,:),'r--');
xlabel('Time step'); ylabel('X Velocity (m/s)'); legend('$x_{true}$','$\hat{x}_{PF}$'); grid on; title('X Velocity');
subplot(2,2,3);
plot(t,x_true(3,2:N+1),'b-'); hold on; plot(t,x_est_pf(3,:),'r--');
xlabel('Time step'); ylabel('Y Position (m)'); legend('$x_{true}$','$\hat{x}_{PF}$'); grid on; title('Y Position');
subplot(2,2,4);
plot(t,x_true(4,2:N+1),'b-'); hold on; plot(t,x_est_pf(4,:),'r--');
xlabel('Time step'); ylabel('Y Velocity (m/s)'); legend('$x_{true}$','$\hat{x}_{PF}$'); grid on; title('Y Velocity');

figure('Name','Trajectory','Color','w');
plot(x_true(1,2:N+1),x_true(3,2:N+1),'b-'); hold on;
plot(x_est_pf(1,:),x_est_pf(3,:),'r--');
plot(z_meas(1,:),z_meas(2,:),'m.','MarkerSize',8);
xlabel('X Position (m)'); ylabel('Y Position (m)');
legend('$x_{true}$','$\hat{x}_{PF}$','$z_{meas}$'); grid on; title('Ballistic Trajectory');

figure('Name','Speed','Color','w');
plot(t,sqrt(x_true(2,2:N+1).^2+x_true(4,2:N+1).^2),'b-'); hold on;
plot(t,sqrt(x_est_pf(2,:).^2+x_est_pf(4,:).^2),'r--');
xlabel('Time step'); ylabel('Speed (m/s)');
legend('$V_{true}$','$\hat{V}_{PF}$'); grid on; title('Speed');

figure('Name','Effective Sample Size','Color','w');
plot(t,N_eff_log,'k-'); hold on;
yline(N_p/3,'r--','$N_{eff}$ threshold','Interpreter','latex');
xlabel('Time step'); ylabel('$N_{eff}$');
title('Effective Sample Size'); grid on;

function f_vec = f_dynamics(x,T,g,beta,Phi,G)
    rho_arr=density(x); rho=rho_arr(1);
    V_mag=sqrt(x(2)^2+x(4)^2);
    f_drag=(-0.5*g*rho/beta)*V_mag*[x(2);x(4)];
    f_vec=Phi*x+G*f_drag+G*[0;-g];
end

function idx = systematic_resample(weights,N_p)
    cumW=cumsum(weights);
    u=(rand(1)+(0:N_p-1))/N_p;
    idx=zeros(1,N_p); j=1;
    for i=1:N_p
        while j<N_p && u(i)>cumW(j); j=j+1; end
        idx(i)=j;
    end
end

function rho = density(x)
    if x(3)<9144; c1=1.227; c2=-1.093e-4;
    else;         c1=1.754; c2=-1.49e-4; end
    rho=[c1*exp(c2*x(3)) c1 c2];
end
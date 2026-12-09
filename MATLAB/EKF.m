clc; clear all; close all;

set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');
set(groot,'DefaultAxesTickLabelInterpreter','latex');
set(groot,'DefaultAxesFontSize',21);
set(groot,'DefaultTextFontSize',21);

load('truth_data.mat');

N=60; T=2; g=9.81; beta=40000; q=1;

Phi=[1 T 0 0;0 1 0 0;0 0 1 T;0 0 0 1];
G=[0.5*T^2 0;T 0;0 0.5*T^2;0 T];
H=[1 0 0 0;0 0 1 0];

Q_d=q*[(T^3)/3 (T^2)/2 0 0;(T^2)/2 T 0 0;0 0 (T^3)/3 (T^2)/2;0 0 (T^2)/2 T];

sigma_y_11=100^2; sigma_y_22=0.017^2;

x0=x_true(:,1);
y0_1=sqrt(x0(1)^2+x0(3)^2);
y0_2=atan2(x0(3),x0(1));
sigma_d2=sigma_y_11*(cos(y0_2))^2+(y0_1^2)*sigma_y_22*(sin(y0_2))^2;
sigma_h2=sigma_y_11*(sin(y0_2))^2+(y0_1^2)*sigma_y_22*(cos(y0_2))^2;
sigma_dh=(sigma_y_11-y0_1^2*sigma_y_22)*sin(y0_2)*cos(y0_2);

x_est_0_0=x0*1.0005;
P_0_0=[sigma_d2 -sigma_d2/T sigma_dh -sigma_dh/T;
       -sigma_d2/T 2*sigma_d2/T^2 -sigma_dh/T 2*sigma_dh/T^2;
       sigma_dh -sigma_dh/T sigma_h2 -sigma_h2/T;
       -sigma_dh/T 2*sigma_dh/T^2 -sigma_h2/T 2*sigma_h2/T^2];

x_est     = zeros(4,N+1);
P_xx_est  = zeros(4,4,N+1);
x_pred    = zeros(4,N);
P_xx_pred = zeros(4,4,N);
z_pred_s  = zeros(2,N);
p_zz_pred = zeros(2,2,N);
P_xz_pred = zeros(4,2,N);
K_n       = zeros(4,2,N);

x_est(:,1)      = x_est_0_0;
P_xx_est(:,:,1) = P_0_0;

t=1:N;

for k=1:N-1
    R_w_bar = R_w_bar_all(:,:,k);
    z_n     = z_meas(:,k);

    F = F_jacobian(x_est(:,k),T,g,beta,Phi,G);

    x_pred(:,k)      = f_dynamics(x_est(:,k),T,g,beta,Phi,G);
    P_xx_pred(:,:,k) = F*P_xx_est(:,:,k)*F' + Q_d;
    z_pred_s(:,k)    = H*x_pred(:,k);
    p_zz_pred(:,:,k) = H*P_xx_pred(:,:,k)*H' + R_w_bar;
    P_xz_pred(:,:,k) = P_xx_pred(:,:,k)*H';
    K_n(:,:,k)       = P_xz_pred(:,:,k)/p_zz_pred(:,:,k);

    innov              = z_n - z_pred_s(:,k);
    x_est(:,k+1)      = x_pred(:,k) + K_n(:,:,k)*innov;
    I_KH               = eye(4) - K_n(:,:,k)*H;
    P_xx_est(:,:,k+1) = I_KH*P_xx_pred(:,:,k)*I_KH' + K_n(:,:,k)*R_w_bar*K_n(:,:,k)';

    spec_Ppred = max(abs(eig(P_xx_pred(:,:,k))));
    spec_Pest  = max(abs(eig(P_xx_est(:,:,k+1))));
    eN_N       = x_true(:,k+1) - x_est(:,k+1);
    beta_N     = (eN_N'/(P_xx_est(:,:,k+1)))*eN_N;

    for m=1:4
        stddev(1,m)=sqrt(P_xx_est(m,m,k+1));
    end

    out_data(k,:)=[k,x_true(:,k+1)',x_est(:,k+1)',innov',spec_Ppred,spec_Pest,eN_N',stddev,beta_N];
end

formatSpec=repmat('%2.3f\t',1,22);
formatSpec=[strtrim(formatSpec),'\n'];
fileID=fopen('EKF_Outdata.dat','w');
fprintf(fileID,formatSpec,out_data');
fclose all;

errors=x_true(:,2:N+1)-x_est(:,2:N+1);
rmse_pos=sqrt(mean(errors(1,:).^2+errors(3,:).^2));
rmse_vel=sqrt(mean(errors(2,:).^2+errors(4,:).^2));
fprintf('EKF Results\n');
fprintf('  Position RMSE : %.2f m\n',rmse_pos);
fprintf('  Velocity RMSE : %.4f m/s\n',rmse_vel);

figure('Name','EKF State Estimates','Color','w');
subplot(2,2,1);
plot(t,x_true(1,2:N+1),'b-'); hold on; plot(t,x_est(1,2:N+1),'r--');
xlabel('Time step'); ylabel('X Position (m)'); legend('$x_{true}$','$x_{est}$'); grid on;
subplot(2,2,2);
plot(t,x_true(2,2:N+1),'b-'); hold on; plot(t,x_est(2,2:N+1),'r--');
xlabel('Time step'); ylabel('X Velocity (m/s)'); legend('$x_{true}$','$x_{est}$'); grid on;
subplot(2,2,3);
plot(t,x_true(3,2:N+1),'b-'); hold on; plot(t,x_est(3,2:N+1),'r--');
xlabel('Time step'); ylabel('Y Position (m)'); legend('$x_{true}$','$x_{est}$'); grid on;
subplot(2,2,4);
plot(t,x_true(4,2:N+1),'b-'); hold on; plot(t,x_est(4,2:N+1),'r--');
xlabel('Time step'); ylabel('Y Velocity (m/s)'); legend('$x_{true}$','$x_{est}$'); grid on;

figure('Name','Trajectory','Color','w');
plot(x_true(1,2:N+1),x_true(3,2:N+1),'b-'); hold on;
plot(x_est(1,2:N+1),x_est(3,2:N+1),'r--');
plot(z_meas(1,:),z_meas(2,:),'m.','MarkerSize',8);
xlabel('X Position (m)'); ylabel('Y Position (m)');
legend('$x_{true}$','$x_{est}$','$z_{meas}$'); grid on;

figure('Name','Speed','Color','w');
plot(t,sqrt(x_true(2,2:N+1).^2+x_true(4,2:N+1).^2),'b-'); hold on;
plot(t,sqrt(x_est(2,2:N+1).^2+x_est(4,2:N+1).^2),'r--');
xlabel('Time step'); ylabel('Speed (m/s)');
legend('$V_{true}$','$V_{est}$'); grid on;

figure('Name','3-sigma Bounds','Color','w');
state_labels={'X Position (m)','X Velocity (m/s)','Y Position (m)','Y Velocity (m/s)'};
for s=1:4
    subplot(2,2,s);
    err_s=x_true(s,2:N+1)-x_est(s,2:N+1);
    sig3_s=3*sqrt(squeeze(P_xx_est(s,s,2:N+1))');
    plot(t,err_s,'b-'); hold on;
    plot(t,sig3_s,'r--'); plot(t,-sig3_s,'r--');
    xlabel('Time step'); ylabel(state_labels{s});
    legend('Error','$3\sigma$'); grid on;
end
sgtitle('EKF Error $\pm 3\sigma$ Bounds','Interpreter','latex');

function f_vec = f_dynamics(x,T,g,beta,Phi,G)
    rho_arr=density(x); rho=rho_arr(1);
    V_mag=sqrt(x(2)^2+x(4)^2);
    f_drag=(-0.5*g*rho/beta)*V_mag*[x(2);x(4)];
    f_vec=Phi*x+G*f_drag+G*[0;-g];
end

function F_jac = F_jacobian(x,T,g,beta,Phi,G)
    rho_arr=density(x); rho=rho_arr(1); c2=rho_arr(3);
    V2=x(2)^2+x(4)^2; V=sqrt(V2);
    f_k=(-0.5*g*rho/beta)*V;
    j11=1; j12=T+(T^2/2)*f_k*(2*x(2)^2+x(4)^2)/V2;
    j13=(T^2/2)*c2*f_k*x(2); j14=(T^2/2)*f_k*x(2)*x(4)/V2;
    j21=0; j22=1+T*f_k*(2*x(2)^2+x(4)^2)/V2;
    j23=T*c2*f_k*x(2); j24=T*f_k*x(2)*x(4)/V2;
    j31=0; j32=(T^2/2)*f_k*x(2)*x(4)/V2;
    j33=1+(T^2/2)*c2*f_k*x(4); j34=T+(T^2/2)*f_k*(x(2)^2+2*x(4)^2)/V2;
    j41=0; j42=T*f_k*x(2)*x(4)/V2;
    j43=T*c2*f_k*x(4); j44=1+T*f_k*(x(2)^2+2*x(4)^2)/V2;
    F_jac=[j11 j12 j13 j14;j21 j22 j23 j24;j31 j32 j33 j34;j41 j42 j43 j44];
end

function rho = density(x)
    if x(3)<9144; c1=1.227; c2=-1.093e-4;
    else;         c1=1.754; c2=-1.49e-4; end
    rho=[c1*exp(c2*x(3)) c1 c2];
end
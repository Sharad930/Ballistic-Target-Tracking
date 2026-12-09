clc; clear; rng('default');

N=60; T=2; g=9.81; beta=40000; q=1;

Phi=[1 T 0 0;0 1 0 0;0 0 1 T;0 0 0 1];
G=[0.5*T^2 0;T 0;0 0.5*T^2;0 T];

Q_d=q*[(T^3)/3 (T^2)/2 0 0;(T^2)/2 T 0 0;0 0 (T^3)/3 (T^2)/2;0 0 (T^2)/2 T];

sigma_y_11=100^2; sigma_y_22=0.017^2;
R_w=[sigma_y_11 0;0 sigma_y_22];

x0=[232000;-2.2552e3;88000;-397.6543];

x_true      = zeros(4,N+1);
x_noise     = zeros(4,N+1);
y_meas      = zeros(2,N);
z_meas      = zeros(2,N);
R_w_bar_all = zeros(2,2,N);

x_true(:,1)  = x0;
x_noise(:,1) = x0;

for k=1:N
    x_true(:,k+1)  = f_dynamics(x_true(:,k),T,g,beta,Phi,G);
    x_noise(:,k+1) = x_true(:,k+1) + chol(Q_d)'*randn(4,1);

    r  = sqrt(x_noise(1,k+1)^2 + x_noise(3,k+1)^2);
    el = atan2(x_noise(3,k+1), x_noise(1,k+1));

    y_meas(:,k) = [r;el] + chol(R_w)'*randn(2,1);
    y1=y_meas(1,k); y2=y_meas(2,k);

    sigma_d2 = sigma_y_11*(cos(y2))^2 + (y1^2)*sigma_y_22*(sin(y2))^2;
    sigma_h2 = sigma_y_11*(sin(y2))^2 + (y1^2)*sigma_y_22*(cos(y2))^2;
    sigma_dh = (sigma_y_11 - y1^2*sigma_y_22)*sin(y2)*cos(y2);
    R_w_bar  = [sigma_d2 sigma_dh;sigma_dh sigma_h2];

    R_w_bar_all(:,:,k) = R_w_bar;
    z_meas(:,k) = [y1*cos(y2);y1*sin(y2)] + chol(R_w_bar)'*randn(2,1);
end

save('truth_data.mat','x_true','x_noise','y_meas','z_meas','R_w_bar_all');
fprintf('Truth data saved.\n');

function f_vec = f_dynamics(x,T,g,beta,Phi,G)
    rho_arr = density(x);
    rho     = rho_arr(1);
    V_mag   = sqrt(x(2)^2+x(4)^2);
    f_drag  = (-0.5*g*rho/beta)*V_mag*[x(2);x(4)];
    f_vec   = Phi*x + G*f_drag + G*[0;-g];
end

function rho = density(x)
    if x(3)<9144
        c1=1.227; c2=-1.093e-4;
    else
        c1=1.754; c2=-1.49e-4;
    end
    rho=[c1*exp(c2*x(3)) c1 c2];
end
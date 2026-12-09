clc;
clear all;
close all;

%% --- Plotting Results ---

data_LKF=readmatrix("LKF_Outdata.dat");
data_EKF=readmatrix("EKF_Outdata.dat");
data_UKF=readmatrix("UKF_Outdata.dat");
data_PF=readmatrix("PF_Outdata.dat");

lw=1.5;
c={'k-','r--','b-.','m:','g--'};
%%
figure(1);
theme('light');
tiledlayout(2,2);
nexttile
hold on;
plot(data_LKF(:,1), data_LKF(:,2)*1e-3, c{1}, 'DisplayName','True State'); 
plot(data_LKF(:,1), data_LKF(:,6)*1e-3, c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,6)*1e-3, c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,6)*1e-3, c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,6)*1e-3, c{5}, 'DisplayName','PF');
xlabel('Time (s)'); ylabel('X1 (km)');
grid on;
nexttile;
hold on;
plot(data_LKF(:,1), data_LKF(:,3), c{1}, 'DisplayName','True State'); 
plot(data_LKF(:,1), data_LKF(:,7), c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,7), c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,7), c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,7), c{5}, 'DisplayName','PF');
xlabel('Time (s)'); ylabel('X2 (m/s)');
grid on;
nexttile;
hold on;
plot(data_LKF(:,1), data_LKF(:,4)*1e-3, c{1}, 'DisplayName','True State'); 
plot(data_LKF(:,1), data_LKF(:,8)*1e-3, c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,8)*1e-3, c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,8)*1e-3, c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,8)*1e-3, c{5}, 'DisplayName','PF');
xlabel('Time (s)'); ylabel('X3 (km)');
grid on;
nexttile;
hold on;
plot(data_LKF(:,1), data_LKF(:,5), c{1}, 'DisplayName','True State'); 
plot(data_LKF(:,1), data_LKF(:,9), c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,9), c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,9), c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,9), c{5}, 'DisplayName','PF');
xlabel('Time (s)'); ylabel('X4 (m/s)');
grid on;
lgd = legend('Orientation', 'horizontal');
lgd.Layout.Tile = 'south';
print(gcf,'1_state','-dpng','-r300');


%%
lw=2.5;
figure(2); 
theme('light');
tiledlayout(2,1);
nexttile
hold on;
plot(data_LKF(:,1), data_LKF(:,10), c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,10), c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,10), c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,10), c{5}, 'DisplayName','PF');
xlabel('Time (s)'); ylabel('Innov. Z1 (m)');
grid on;
nexttile;
hold on;
plot(data_LKF(:,1), data_LKF(:,11), c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,11), c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,11), c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,11), c{5}, 'DisplayName','PF');
xlabel('Time (s)'); ylabel('Innov.  Z2 (m)');
grid on; 
lgd = legend('Orientation', 'horizontal');
lgd.Layout.Tile = 'south';
print(gcf,'2_innov','-dpng','-r300');

%%
figure(3);
theme('light');
tiledlayout(2,1)
nexttile;
hold on;
plot(data_LKF(:,1), data_LKF(:,12), c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,12), c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,12), c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,12), c{5}, 'DisplayName','PF');
ylabel('$\rho_{Pred.}$');
grid on;
xlim([50 60]);
title('Spectral Radii');

nexttile
hold on;
plot(data_LKF(:,1), data_LKF(:,13), c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,13), c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,13), c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,13), c{5}, 'DisplayName','PF');
xlabel('Time (s)'); 
ylabel('$\rho_{Updated}$');
grid on;
xlim([50 60]);
lgd = legend('Orientation', 'horizontal');
lgd.Layout.Tile = 'south';
print(gcf,'3b_spec_radii','-dpng','-r300');
%%
figure(4);
theme('light');
tiledlayout(2,2);
nexttile 
hold on;
plot(data_LKF(:,1), data_LKF(:,14), c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,14), c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,14), c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,14), c{5}, 'DisplayName','PF');
xlabel('Time (s)'); ylabel('Error X1 (m)');
grid on; 
nexttile;
hold on;
plot(data_LKF(:,1), data_LKF(:,15), c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,15), c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,15), c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,15), c{5}, 'DisplayName','PF');
xlabel('Time (s)'); ylabel('Error X2 (m/s)');
grid on;
nexttile;
hold on;
plot(data_LKF(:,1), data_LKF(:,16), c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,16), c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,16), c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,16), c{5}, 'DisplayName','PF');
xlabel('Time (s)'); ylabel('Error X3 (m)');
grid on;
nexttile;
hold on;
plot(data_LKF(:,1), data_LKF(:,17), c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,17), c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,17), c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,17), c{5}, 'DisplayName','PF');
xlabel('Time (s)'); ylabel('Error X4 (m/s)');
grid on;
lgd = legend('Orientation', 'horizontal');
lgd.Layout.Tile = 'south';
print(gcf,'4_error','-dpng','-r300');
%%
figure(5); hold on;
theme('light');
state=9;
aaa=30;
tiledlayout(2,2)
nexttile
hold on;
data_load=data_LKF;
time_vec=data_load(:,1);
mean_val=data_load(:,state+8);
upper = mean_val + 3*data_load(:,state+12);
lower = mean_val - 3*data_load(:,state+12);
fill([time_vec', fliplr(time_vec')], [upper', fliplr(lower')], 'b', 'FaceAlpha', 0.2, 'EdgeColor', 'none','HandleVisibility', 'off');
plot(time_vec, mean_val, 'b', 'LineWidth', 2, 'DisplayName', 'LKF');
grid on;
xlim([0 aaa]);
% ylim([-6500 6500])
% xlabel('Time (s)');
ylabel(sprintf('Error, x%d',state-5));
title('LKF');
clear mean_val lower upper data_load
nexttile
hold on;
data_load=data_EKF;
time_vec=data_load(:,1);
mean_val=data_load(:,state+8);
upper = mean_val + 3*data_load(:,state+12);
lower = mean_val - 3*data_load(:,state+12);
fill([time_vec', fliplr(time_vec')], [upper', fliplr(lower')], 'm', 'FaceAlpha', 0.2, 'EdgeColor', 'none','HandleVisibility', 'off');
plot(time_vec, mean_val, 'm', 'LineWidth', 2, 'DisplayName', 'EKF');
grid on;
xlim([0 aaa]);
% ylim([-6500 6500])
% xlabel('Time (s)');
% ylabel(sprintf('Error, x%d',state-5));
title('EKF');
clear mean_val lower upper data_load

nexttile
hold on;
data_load=data_UKF;
time_vec=data_load(:,1);
mean_val=data_load(:,state+8);
upper = mean_val + 3*data_load(:,state+12);
lower = mean_val - 3*data_load(:,state+12);
fill([time_vec', fliplr(time_vec')], [upper', fliplr(lower')], 'c', 'FaceAlpha', 0.2, 'EdgeColor', 'none','HandleVisibility', 'off');
plot(time_vec, mean_val, 'c', 'LineWidth', 2, 'DisplayName', 'UKF');
grid on;
xlim([0 aaa]);
% ylim([-6500 6500])
xlabel('Time (s)');
ylabel(sprintf('Error, x%d',state-5));
title('UKF');
clear mean_val lower upper data_load

nexttile
hold on;
data_load=data_PF;
time_vec=data_load(:,1);
mean_val=data_load(:,state+8);
upper = mean_val + 3*data_load(:,state+12);
lower = mean_val - 3*data_load(:,state+12);
fill([time_vec', fliplr(time_vec')], [upper', fliplr(lower')], 'r', 'FaceAlpha', 0.2, 'EdgeColor', 'none','HandleVisibility', 'off');
plot(time_vec, mean_val, 'r', 'LineWidth', 2, 'DisplayName', 'UKF');
grid on;
% ylim([-6500 10000])
xlim([0 aaa]);
xlabel('Time (s)');
% ylabel(sprintf('Error, x%d',state-5));
title('PF');
clear mean_val lower upper data_load
print(gcf,sprintf('5_error_with3sig_X%d',state-5),'-dpng','-r300');

%%
figure(6);
theme('light');
hold on;
dd1=chi2inv(0.05, 4);
dd2=chi2inv(1-0.05, 4);
plot(data_LKF(:,1), data_LKF(:,22), c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,22), c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,22), c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,22), c{5}, 'DisplayName','PF');
yline(dd2, 'k--','HandleVisibility','off'); yline(dd1, 'k--','HandleVisibility','off'); % Confidence intervals
xlabel('Time (s)'); ylabel('NEES');
grid on; 
legend('Orientation', 'horizontal','Location','best');
print(gcf,'6_NEES_ALL','-dpng','-r300');

figure(7);
theme('light');
hold on;
dd1=chi2inv(0.05, 4);
dd2=chi2inv(1-0.05, 4);
% plot(data_LKF(:,1), data_LKF(:,22), c{2}, 'DisplayName','LKF');
plot(data_EKF(:,1), data_EKF(:,22), c{3}, 'DisplayName','EKF');
plot(data_UKF(:,1), data_UKF(:,22), c{4}, 'DisplayName','UKF');
plot(data_PF(:,1), data_PF(:,22), c{5}, 'DisplayName','PF');
yline(dd2, 'k--','HandleVisibility','off'); yline(dd1, 'k--','HandleVisibility','off'); % Confidence intervals
xlabel('Time (s)'); ylabel('NEES');
grid on; 
legend('Orientation', 'horizontal','Location','best');
print(gcf,'6_NEES_EKF_UKF','-dpng','-r300');




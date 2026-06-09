%% 四智能体一阶线性多智能体系统一致性控制仿真
% 智能体动力学：x_i_dot = u_i
% 一致性控制律：u_i = sum_j a_ij * (x_j - x_i)
% 矩阵形式：x_dot = -L * x，其中 L 为通信拓扑的拉普拉斯矩阵

clear;
clc;
close all;

%% 1. 定义通信拓扑
% 邻接矩阵 A 中，a_ij = 1 表示智能体 i 与智能体 j 之间存在通信连接。
% 这里采用无向环形拓扑：1-2-3-4-1，保证通信图连通。
A = [0 1 0 1;
     1 0 1 0;
     0 1 0 1;
     1 0 1 0];

% 度矩阵 D 的对角元素等于每个智能体的邻居数量。
D = diag(sum(A, 2));

% 拉普拉斯矩阵 L = D - A。
L = D - A;

%% 2. 设置初始状态和仿真时间
x0 = [8; -2; 5; 1];             % 四个智能体的初始状态
average_state = mean(x0);       % 连通无向图下最终一致值为初始状态平均值
tspan = [0 10];                 % 仿真时间区间，单位为秒

%% 3. 使用一致性控制律进行仿真
% 控制输入为 u = -L*x，代入 x_dot = u 后得到闭环系统 x_dot = -L*x。
dynamics = @(t, x) -L * x; %#ok<NASGU> % t 为 ode45 所需参数，系统本身为时不变系统
[t, x] = ode45(dynamics, tspan, x0);

% 计算每个时刻的控制输入，便于查看控制律的作用（每一行为一个时刻）。
u = -(L * x.').'; %#ok<NASGU>

%% 4. 计算一致性误差
% 误差定义为每个智能体状态与一致值（初始平均值）之差。
consensus_error = x - average_state;
error_norm = vecnorm(consensus_error, 2, 2);

%% 5. 绪制状态轨迹与一致性误差
figure('Color', 'w', 'Name', '四智能体一致性控制仿真');

subplot(2, 1, 1);
plot(t, x, 'LineWidth', 1.8);
hold on;
yline(average_state, 'k--', 'LineWidth', 1.4, 'Label', '一致值');
hold off;
grid on;
xlabel('时间 t (s)');
ylabel('状态 x_i(t)');
title('四个智能体的状态轨迹');
legend('智能体 1', '智能体 2', '智能体 3', '智能体 4', ...
       '一致值', 'Location', 'best');

subplot(2, 1, 2);
plot(t, consensus_error, 'LineWidth', 1.6);
hold on;
plot(t, error_norm, 'k--', 'LineWidth', 1.8);
yline(0, 'Color', [0.4 0.4 0.4], 'LineStyle', ':');
hold off;
grid on;
xlabel('时间 t (s)');
ylabel('一致性误差');
title('各智能体一致性误差及误差范数');
legend('e_1', 'e_2', 'e_3', 'e_4', '||e||_2', 'Location', 'best');

% 在命令窗口输出关键矩阵和仿真结果。
disp('邻接矩阵 A =');
disp(A);
disp('拉普拉斯矩阵 L =');
disp(L);
fprintf('理论一致值（初始状态平均值）为：%.4f\n', average_state);
fprintf('仿真结束时的一致性误差范数为：%.6e\n', error_norm(end));

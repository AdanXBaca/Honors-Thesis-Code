clear;
close all;

% Obstacle discovery problem with 3 cars and fixed start/end positions.
% Obstacles are initially unknown; each car detects them on approach
% and the fleet replans from the current position.

COLORS = [
    0.0000, 0.5370, 0.8410; % brighter blue
    0.9500, 0.4250, 0.1980; % brighter red
    1.0000, 0.7940, 0.2250; % brighter yellow
];

cars = 3;
d = 0.125;
obs_tol = d;

domain_x = [-1.5, 1.5];
domain_y = [-1.25, 1.25];

xs = zeros(3*cars,1);
xf = zeros(3*cars,1);

xs(1:3) = [-1.5; 0; 0];
xf(1:3) = [1.5; 0; 0];

xs(4:6) = [-1.5; -1.25; pi/4];
xf(4:6) = [1.5; 1.25; pi/4];

xs(7:9) = [0; -1.25; pi/2];
xf(7:9) = [-1.5; 1.25; pi/2];

T = 5;
dt = 0.1;
t = 0:dt:T;

W = 2*ones(1, cars);
sigma = 1;
tau = 0.24;
kappa = 1;
max_iter = 10000;
gd_rate = 0.05;
tol = 0.001;
end_of_path_tol = 0.01;

min_dist = 2 * d + 0.05;

num_obs = 10;
r_min = 0.1;
r_max = 0.2;

[xC, r] = generateDisjointCircles(-1 , 1, -1, 1, r_min, r_max, min_dist, num_obs);

num_obstacles = size(xC, 2);
obstacle_detection_times = inf(1, num_obstacles);

if ~isempty(xC)
    check = false(1, num_obstacles);
    for i = 1:cars
        start = xs((3*(i-1)+1):(3*i-1));
        final = xf((3*(i-1)+1):(3*i-1));
        for c = 1:num_obstacles
            obstacle_center = xC(:, c);
            obstacle_radius = r(c);
            if norm(obstacle_center - start) < obstacle_radius + min_dist || ...
               norm(obstacle_center - final) < obstacle_radius + min_dist
                check(c) = true;
            end
        end
    end
    xC = xC(:, ~check);
    r = r(~check);
    obstacle_detection_times = obstacle_detection_times(~check);
    num_obstacles = size(xC, 2);
end

u_list = {};
x_list = {};
dt_list = {};
detection_times = cell(1, cars);

x_current = xs;
x_full = x_current;
t_full = 0;
t_current = t;
replanning_step = 1;

cars_finished = false(1, cars);

while ~all(cars_finished)
    xC_known = xC(:, obstacle_detection_times < inf);
    r_known = r(obstacle_detection_times < inf);

    [u, x, p, howManyIter] = HJBSolveCollabPlanning(x_current, xf, W, d, t_current, xC_known, r_known, ...
        sigma, tau, kappa, max_iter, gd_rate, tol);

    u_list{replanning_step} = u;
    x_list{replanning_step} = x;
    dt_list{replanning_step} = dt;

    obstacle_detection_occurred = false;
    j = size(x, 2);
    while j >= 1
        x_current = x(:, j);
        x_full = [x_full, x_current];
        t_full = [t_full, t_full(end) + dt];

        for i = 1:cars
            if ~cars_finished(i)
                car_pos = x_current(3*i-2:3*i-1);

                for obs_idx = 1:num_obstacles
                    if obstacle_detection_times(obs_idx) == inf
                        obstacle_center = xC(:, obs_idx);
                        obstacle_radius = r(obs_idx);
                        distance = norm(car_pos - obstacle_center) - obstacle_radius;
                        if distance < obs_tol
                            obstacle_detection_occurred = true;
                            obstacle_detection_times(obs_idx) = t_full(end);
                            fprintf('Obstacle detected by car %d at time %.2f\n', i, t_full(end));
                            detection_times{i} = [detection_times{i}, t_full(end)];
                            break;
                        end
                    end
                end
                if obstacle_detection_occurred
                    break;
                end
            end
        end

        if obstacle_detection_occurred
            xs = x_current;
            t_remaining = t_current(1:j) - t_current(1);
            if isempty(t_remaining) || t_remaining(end) == 0
                t_current = 0:dt:T - t_full(end);
            else
                t_current = 0:dt:t_remaining(end);
            end
            replanning_step = replanning_step + 1;
            break;
        else
            for i = 1:cars
                if ~cars_finished(i)
                    car_pos = x_current(3*i-2:3*i-1);
                    car_goal = xf(3*i-2:3*i-1);
                    if norm(car_pos - car_goal) <= end_of_path_tol
                        cars_finished(i) = true;
                        fprintf('Car %d has reached their goal at time %.2f\n', i, t_full(end));
                    end
                end
            end
            if all(cars_finished)
                break;
            end
            j = j - 1;
        end
    end
    if ~obstacle_detection_occurred
        break;
    end
end

u_list{replanning_step} = u;
x_list{replanning_step} = x;
dt_list{replanning_step} = dt;

%% plot results
pause(5);
close all;
S = sin(0:2*pi/100:2*pi);
C = cos(0:2*pi/100:2*pi);

figure;
axis([domain_x(1)-0.5, domain_x(2)+0.5, domain_y(1)-0.5, domain_y(2)+0.5]);
axis equal;
hold on;

for i = 1:cars
    plot(xs(3*i-2), xs(3*i-1), '.', 'Color', COLORS(i,:), 'MarkerSize', 25);
    plot(xf(3*i-2), xf(3*i-1), '*', 'Color', COLORS(i,:), 'MarkerSize', 10);
end

num_steps = size(x_full, 2);

for n = 1:num_steps
    clf;
    hold on;
    axis([domain_x(1)-0.5, domain_x(2)+0.5, domain_y(1)-0.5, domain_y(2)+0.5]);
    axis equal;

    for m = 1:num_obstacles
        if obstacle_detection_times(m) <= t_full(n)
            fill(xC(1,m) + r(m)*C, xC(2,m) + r(m)*S, 'k', 'edgecolor', 'none');
        else
            fill(xC(1,m) + r(m)*C, xC(2,m) + r(m)*S, [0.8, 0.8, 0.8], 'edgecolor', 'none');
        end
    end

    for i = 1:cars
        plot(x_full(3*i-2, 1:n), x_full(3*i-1, 1:n), '-', 'Color', COLORS(i,:), 'LineWidth', 2);
        plot(x_full(3*i-2, n) + d*C, x_full(3*i-1, n) + d*S, '-', 'linewidth', 1, 'color', [0.6 0.6 0.6]);
        drawCar(x_full(3*i-2, n), x_full(3*i-1, n), 0.07, 0.04, x_full(3*i, n), COLORS(i,:), 1);
    end

    for i = 1:cars
        plot(xf(3*i-2), xf(3*i-1), '*', 'Color', COLORS(i,:), 'MarkerSize', 10);
    end

    title(sprintf('Time t=%.2f', t_full(n)), 'FontSize', 16);

    for i = 1:cars
        if any(abs(detection_times{i} - t_full(n)) < dt/2)
            title(sprintf('Time t=%.2f\nCar %d detected an obstacle, replanning...', t_full(n), i), 'FontSize', 16);
            plot(x_full(3*i-2, n), x_full(3*i-1, n), 's', 'Color', 'r', 'MarkerSize', 10, 'LineWidth', 2);
            pause(1);
            break;
        end
    end

    drawnow;
    pause(0.1);
end

clear;
close all;


rng(12);

COLORS = [
    0.0000, 0.5370, 0.8410; % brighter blue
    0.9500, 0.4250, 0.1980; % brighter red
    1.0000, 0.7940, 0.2250; % brighter yellow
    0.5940, 0.2840, 0.6560; % brighter purple
    0.5660, 0.7740, 0.2880; % brighter green
    0.4010, 0.8450, 1.0000; % brighter cyan
    0.7350, 0.1780, 0.2840; % brighter dark red
    0.4000, 0.4000, 0.4000; % brighter dark gray
    0.7000, 0.7000, 0.7000; % brighter light gray
    1.0000, 0.6000, 0.1000; % brighter orange
    ];

cars = 3;
[xC, ~] = generateDisjointCircles(-1, 1, -1, -0.25, 0.125, 0.125, 0, cars);
start_x = xC(1,:)';
start_y = xC(2,:)';
start_theta = 2 * pi * rand(cars,1);

[xC, ~] = generateDisjointCircles(-1, 1, 0.25, 1, 0.125, 0.125, 0, cars);
end_x = xC(1,:)';
end_y = xC(2,:)';
end_theta = 2 * pi * rand(cars,1);

xs = zeros(3*cars,1);
xf = zeros(3*cars,1);

for i = 1:cars
    indices = (3*(i-1)+1):(3*i);
    xs(indices) = [start_x(i); start_y(i); start_theta(i)];
    xf(indices) = [end_x(i); end_y(i); end_theta(i)];
end

M = zeros(cars);

for i = 1:cars
    indices_i = (3*(i-1)+1):(3*(i-1)+2);
    xs_i = xs(indices_i);
    for j = 1:cars
        indices_j = (3*(j-1)+1):(3*(j-1)+2);
        xf_j = xf(indices_j);
        M(i,j) = norm(xs_i - xf_j);
    end
end

M_rank = rank_mat(M);
[z, assignment] = threshold_algorithm(M_rank);
fprintf('Optimal bottleneck cost: %f\n', z);
fprintf('Optimal assignment:\n');
disp(assignment);

xf_new = zeros(size(xf));

for i = 1:cars
    start_indices = (3*(i-1)+1):(3*i);
    end_indices = (3*(assignment(i)-1)+1):(3*assignment(i));
    xf_new(start_indices) = xf(end_indices);
end

xf = xf_new;


xC_known = [];
r_known = [];

num_obs = 5;
[xC_unknown, r_unknown] = generateDisjointCircles(-1,1,-1,1,0.1,0.2,0.15,num_obs);
xC = xC_unknown;
r = r_unknown;


if ~(isempty(xC_unknown))
    for i = 1:(length(xs)/6)
        indices = 6*(i-1)+1:6*i;
        start = xs(indices);
        final = xf(indices);

        for c = 1:length(r_unknown)
            check(c) = (norm(xC_unknown(:,c) - final(1:2)) < r_unknown(c)) || (norm(xC_unknown(:,c) - start(1:2)) < r_unknown(c)) ;
            check(c) = check(c) || (norm(xC_unknown(:,c) - final(4:5)) < r_unknown(c)) || (norm(xC_unknown(:,c) - start(4:5)) < r_unknown(c));
        end

        xC_unknown(:,check) = [];
        r_unknown(check) = [];
    end
end

T = 5;
dt = 0.1;
t = 0:dt:T;

W = 2*ones(1, cars);
sigma = 1;
tau = 0.24;
kappa = 1;
d = 0.125;
max_iter = 10000;
gd_rate = 0.05;
tol = 0.001;
end_of_path_tol = 0.01;
obs_tol = d;

u_list = {};
x_list = {};
dt_list = {};
detection_indices = cell(1, cars);
detection_times = cell(1, cars);

x_current = xs; 
x_full = x_current; % full path of all cars over time
t_full = 0; % total time
t_current = t; 
replanning_step = 1; 

cars_finished = false(1, cars);

while ~all(cars_finished)
    [u, x, p, howManyIter] = HJBSolveCollabPlanning(x_current, xf, W, d, t_current, xC_known, r_known, ...
        sigma, tau, kappa, max_iter, gd_rate, tol);

    u_list{replanning_step} = u;
    x_list{replanning_step} = x;
    dt_list{replanning_step} = dt;

    obstacle_detected = false;
    j = size(x, 2); 
    while j >= 1
        x_current = x(:, j);
        x_full = [x_full, x_current];
        t_full = [t_full, t_full(end) + dt];

        for i = 1:cars
            if ~cars_finished(i)
                car_pos = x_current(3*i-2:3*i-1);

                obs_idx = 1;
                while obs_idx <= length(r_unknown)
                    obstacle_center = xC_unknown(:, obs_idx);
                    obstacle_radius = r_unknown(obs_idx);
                    distance = norm(car_pos - obstacle_center) - obstacle_radius;
                    if distance < obs_tol
                        obstacle_detected = true;
                        detected_car = i;
                        xC_known = [xC_known, obstacle_center];
                        r_known = [r_known, obstacle_radius];
                        xC_unknown(:, obs_idx) = [];
                        r_unknown(obs_idx) = [];
                        fprintf('Obstacle detected by car %d at time %.2f\n', i, t_full(end));

                        detection_times{i} = [detection_times{i}, t_full(end)];
                        detection_indices{i} = [detection_indices{i}, length(t_full)];
                        break;
                    else
                        obs_idx = obs_idx + 1;
                    end
                end
                if obstacle_detected
                    break;
                end
            end
        end

        if obstacle_detected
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
                        fprintf('car %d has reached their goal at time %.2f\n', i, t_full(end));
                    end
                end
            end
            if all(cars_finished)
                break; 
            end
            j = j - 1;
        end
    end
    if ~obstacle_detected
        break; 
    end
end

u_list{replanning_step} = u;
x_list{replanning_step} = x;
dt_list{replanning_step} = dt;


%% plot results

close all;
S = sin(0:2*pi/100:2*pi);
C = cos(0:2*pi/100:2*pi);

figure;
axis([-1.5 1.5 -1.25 1.25]);
% axis equal;
hold on;

for m = 1:length(r_known)
    fill(xC_known(1,m) + r_known(m)*C, xC_known(2,m) + r_known(m)*S, 'k', 'edgecolor', 'none');
end

for m = 1:length(r_unknown)
    fill(xC_unknown(1,m) + r_unknown(m)*C, xC_unknown(2,m) + r_unknown(m)*S, [0.8 0.8 0.8], 'edgecolor', 'none');
end

for i = 1:cars
    plot(xs(3*i-2), xs(3*i-1), '.', 'Color', COLORS(i,:), 'MarkerSize', 25);
    plot(xf(3*i-2), xf(3*i-1), '*', 'Color', COLORS(i,:), 'MarkerSize', 10);
end

num_steps = size(x_full, 2);

for n = 1:num_steps
    clf; hold on; axis([-1.5 1.5 -1.25 1.25]); axis equal;
    
    for m = 1:size(xC, 2)
        fill(xC(1,m) + r(m)*C, xC(2,m) + r(m)*S, [0.8 0.8 0.8], 'edgecolor', 'none');
    end
    for m = 1:size(xC_known, 2)
        fill(xC_known(1,m) + r_known(m)*C, xC_known(2,m) + r_known(m)*S, 'k', 'edgecolor', 'none');
    end
    
    for i = 1:cars
        plot(x_full(3*i-2, 1:n), x_full(3*i-1, 1:n), '-', 'Color', COLORS(i,:), 'LineWidth', 2);
        plot(x_full(3*i-2, n) + d*C, x_full(3*i-1, n) + d*S, '-', 'linewidth', 1, 'color', [0.6 0.6 0.6]);
        drawCar(x_full(3*i-2, n), x_full(3*i-1, n), 0.07, 0.04, x_full(3*i, n), COLORS(i,:), 1);
    end
    
    for i = 1:cars
        plot(xs(3*i-2), xs(3*i-1), '.', 'Color', COLORS(i,:), 'MarkerSize', 25);
        plot(xf(3*i-2), xf(3*i-1), '*', 'Color', COLORS(i,:), 'MarkerSize', 10);
    end
    
    title(sprintf('Time t=%.2f', t_full(n)), 'FontSize', 16);
    
    detection_occurred = false;
    for i = 1:cars
        if any(abs(detection_times{i} - t_full(n)) < dt/2)
            detection_occurred = true;
            title(sprintf('Time t=%.2f\nCar %d detected obstacle, replanning...', t_full(n), i), 'FontSize', 16);
            plot(x_full(3*i-2, n), x_full(3*i-1, n), 's', 'Color', 'r', 'MarkerSize', 10, 'LineWidth', 2);
            pause(1); 
            break;
        end
    end
    
    drawnow;
    pause(0.1);
end


figure; 
hold on;
axis([-1.5 1.5 -1.25 1.25]);
% axis equal;

for m = 1:size(xC, 2)
    fill(xC(1,m) + r(m)*C, xC(2,m) + r(m)*S, [0.8 0.8 0.8], 'edgecolor', 'none');
end
for m = 1:size(xC_known, 2)
    fill(xC_known(1,m) + r_known(m)*C, xC_known(2,m) + r_known(m)*S, 'k', 'edgecolor', 'none');
end

for i = 1:cars
    plot(x_full(3*i-2, :), x_full(3*i-1, :), '-', 'Color', COLORS(i,:), 'LineWidth', 2);
    plot(xs(3*i-2), xs(3*i-1), '.', 'Color', COLORS(i,:), 'MarkerSize', 25);
    plot(xf(3*i-2), xf(3*i-1), '*', 'Color', COLORS(i,:), 'MarkerSize', 10);
    drawCar(x_full(3*i-2, end), x_full(3*i-1, end), 0.07, 0.04, x_full(3*i, end), COLORS(i,:), 1);
end



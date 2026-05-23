clear; close all;

% 8 car assignment problem with obstacles in the middle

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

cars = 8;

start_x = -1.5 + 3 * rand(cars,1);
start_y = -1.25 + 0.5 * rand(cars,1);
start_theta = 2 * pi * rand(cars,1);

end_x = -1.5 + 3 * rand(cars, 1);
end_y = 0.75 + 0.5 *rand(cars,1);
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

%% declare max angular acceleration for each car
W = 2 * ones(1, cars);

%% declare collision radius
d = 0.125;

%% declare time limit and step size
T = 5;
dt = 0.1;
t = 0:dt:T;

%% declare obstacles
[xC, r] = generateDisjointCircles(-1.25, 1.25, -1.0, 1.0, 0.1, 0.2, 0.3, 15);

if ~(isempty(xC))
    check = false(1, length(r));
    for i = 1:cars
        start = xs((3*(i-1)+1):(3*(i-1)+2));
        final = xf((3*(i-1)+1):(3*(i-1)+2));
        for c = 1:length(r)
            obstacle_center = xC(:, c);
            obstacle_radius = r(c);
            if norm(obstacle_center - start) < obstacle_radius + 0.05
                check(c) = true;
            end
            if norm(obstacle_center - final) < obstacle_radius + 0.05
                check(c) = true;
            end
        end
    end
    xC = xC(:, ~check);
    r = r(~check);
end

%% declare parameters for PDHG
sigma = 1;
tau = 0.24;
kappa = 1;
max_iter = 10000;
gd_rate = 0.05;
tol = 0.001;

%% Solve HJB equation
[u,x,p,howManyIter] = HJBSolveCollabPlanning(xs,xf,W,d,t,xC,r,sigma,tau,kappa,max_iter,gd_rate,tol);

%% plot results
close all;
S = sin(0:2*pi/100:2*pi);
C = cos(0:2*pi/100:2*pi);

figure; hold on;
for j = round(linspace(length(t), 5, 20))
    clf; hold on;
    for m = 1:length(r)
        fill(xC(1,m)+r(m)*C,xC(2,m)+r(m)*S,'k','edgecolor','none');
    end
    for i = 1:round(length(xf)/3)
        plot(xf(3*i-2),xf(3*i-1),'Marker','*','Color',COLORS(i,:),'MarkerSize',10);
        plot(x(3*i-2,j:length(t)),x(3*i-1,j:length(t)),'color',COLORS(i,:),'linewidth',2);
        drawCar(x(3*i-2,j),x(3*i-1,j),0.07,0.04,x(3*i,j),COLORS(i,:),1);
        plot(x(3*i-2,j)+d*C/2,x(3*i-1,j)+d*S/2,'-','linewidth',2,'color',[0.6 0.6 0.6]);
    end
    TIT=title(sprintf("$t = %.3f$",T-t(j)));
    TIT.Interpreter = 'latex'; TIT.FontSize = 30;
    axis([-1.5-0.25, 1.5+0.25, -1.25-0.25, 1.25+0.25]);
    axis equal;
    pause(0.5);
end

clear;
close all;

% 8 car problem, 4 on top, 4 on bottom with crossing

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

%% declare starting and ending positions

cars = 8;

start_x_bottom = linspace(-0.8, 0.8, 4)';
start_y_bottom = -0.75 * ones(4,1);
start_theta_bottom = pi/2 * ones(4,1);

start_x_top = linspace(0.8, -0.8, 4)';
start_y_top = 0.75 * ones(4,1);
start_theta_top = -pi/2 * ones(4,1);

start_x = [start_x_bottom; start_x_top];
start_y = [start_y_bottom; start_y_top];
start_theta = [start_theta_bottom; start_theta_top];

end_x_bottom = start_x_top;
end_y_bottom = start_y_top;
end_theta_bottom = -pi/2 * ones(4,1);

end_x_top = start_x_bottom;
end_y_top = start_y_bottom;
end_theta_top = pi/2 * ones(4,1);

end_x = [end_x_bottom; end_x_top];
end_y = [end_y_bottom; end_y_top];
end_theta = [end_theta_bottom; end_theta_top];

xs = zeros(3*cars,1);
xf = zeros(3*cars,1);

for i = 1:cars
    indices = (3*(i-1)+1):(3*i);
    xs(indices) = [start_x(i); start_y(i); start_theta(i)];
    xf(indices) = [end_x(i); end_y(i); end_theta(i)];
end


%% declare max angular acceleration for each car
W = 2 * ones(1, cars);

%% declare collision radius
d = 0.125;

%% declare time limit and step size
T = 5;
dt = 0.1;
t = 0:dt:T;

xC = [];
r = [];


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
for j = round(linspace(length(t), 11, 20))
    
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
    axis([-1.5 1.5 -1.25 1.25]);
    % axis equal;
    pause(0.5);
end
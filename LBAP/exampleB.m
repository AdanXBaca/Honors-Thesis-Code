clear; close all;

% 8 car problem, initially oriented randomly around a circle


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


%% initialize the problem as cars around a unit circle
cars = 8;
radius = 1;
theta = linspace(0, 2*pi, cars+1);
theta(end) = [];


xs = zeros(3*cars, 1);
xf = zeros(3*cars, 1);
for i = 1:cars
    xs(3*i-2) = radius * cos(theta(i));
    xs(3*i-1) = radius * sin(theta(i));
    xs(3*i) = rand * 2 * pi;

    xf(3*i-2) = radius * cos(theta(i) + pi);
    xf(3*i-1) = radius * sin(theta(i) + pi);
    xs(3*i) = rand * 2 * pi;
end


%% declare max angular acceleration for each car
W = 2 * ones(1, cars);

%% declare collision radius
d = 0.125;

%% declare time limit and step size
T = 5;

dt = 0.1;
t = 0:dt:T;

%% declare multiple circles
[xC, r] = generateDisjointCircles(-0.6, 0.6, -0.6, 0.6, 0.1, 0.15, 0.2, 10);

% check circle positions are valid
if ~(isempty(xC))
    for i = 1:(length(xs)/6)
        indices = 6*(i-1)+1:6*i;
        start = xs(indices);
        final = xf(indices);
    
        for c = 1:length(r)
            check(c) = (norm(xC(:,c) - final(1:2)) < r(c)) || (norm(xC(:,c) - start(1:2)) < r(c)) ;
            check(c) = check(c) || (norm(xC(:,c) - final(4:5)) < r(c)) || (norm(xC(:,c) - start(4:5)) < r(c));
        end
    
        xC(:,check) = []; 
        r(check) = [];
    end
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

count = 1;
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
    axis([-1.5 1.5 -1.5 1.5]);
    axis off;
    pause(0.1);
    count = count +1;
end

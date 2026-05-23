clear; 

%
% In this example, we have 3 agents exhibiting isotropic motion 
% They will travel to their final points while trying to maintain
% formation as an equilateral triangle. 
%

% choose side length for the triangle
d = 1/2;

% choose initial points and final points
x_init = [2;-2;0;-2;-2;-2]; 
xf = [0; 1.7; 0; 1.7; 0; 1.7] + (d/sqrt(3))*[cos(pi/2);sin(pi/2);cos(pi/2 + 2*pi/3);sin(pi/2 + 2*pi/3);cos(pi/2+4*pi/3);sin(pi/2 + 4*pi/3)];

% obstacles (xC = centers, r = radii)
xC = [-0.025;-1/2];
r = 1/2;
%xC = []; r = []; % for no obstacles leave these empty 

% choose weights which balance penalty for breaking formation or spending
% time away from final point
W1 = 0.5; % importance of minimizing travel time 
W2 = 3; % importance of keeping formation

% seed to get exact results from paper
rng(12092025);

% choose horizon time and dt
T = 6.1; 
dt = 0.1;
sig = 1; tau = 0.25/sig; kap = 1; tol = 5e-4; max_iter = 50000;
timer = tic;
[u,x,p,how_many_iter] =  SolveHJB(x_init,xf,T,dt,xC,r,d,W1,W2,sig,tau,kap,tol,max_iter);
fprintf('Algorithm converged to tolerance %.4e after %i iterations and %.2f seconds\n',tol,how_many_iter,toc(timer));

%% plot results
num_agents = length(x_init)/2;
F = figure(11);
J = size(x,2);
t = 0:dt:T;
for i = 1:num_agents
   COLOR{i} = 0.3 + 0.7*rand(1,3); COLOR{i}(randi(3))= 0; 
end

% Predefined colors for 3-agent case
COLOR(1:3) = {[0.7597, 0, 0.8282], [0.5995, 0.4870, 0], [0,0.5848, 0.9568]};

s        = 0:2*pi/100:2*pi;
Nframes  = 5;                % ← change this to save more or fewer frames
jList    = round(linspace(J, 2, Nframes));
count    = 1;

figure;
for idx = 1:numel(jList)
    j = jList(idx);

    clf; hold on;
    % draw obstacles
    for i = 1:length(r)
        fill(xC(1,i)+r(i)*cos(s), xC(2,i)+r(i)*sin(s), 'k', 'EdgeColor','none');
    end
    % draw each agent
    for i = 1:num_agents
        ind = (2*(i-1)+1):(2*i);
        plot(x(ind(1),J),     x(ind(2),J),     '.', 'MarkerSize',20, 'Color',COLOR{i});
        plot(x(ind(1),j:J),   x(ind(2),j:J),   '-', 'LineWidth',2, 'Color',COLOR{i});
        plot(x(ind(1),j),     x(ind(2),j),     '.', 'MarkerSize',20, 'Color',COLOR{i});
        plot(xf(ind(1)),      xf(ind(2)),      '.', 'MarkerSize',20, 'Color',COLOR{i});
    end

    TITLE = title(sprintf('$t=%.2f$', t(J - j + 1)));
    TITLE.FontSize     = 15;
    TITLE.Interpreter  = 'latex';

    axis([-3 3 -3 3]);
    axis square;
    axis off;

    count = count + 1;

    % optional: to watch it play in real time
    % pause(0.05)
end

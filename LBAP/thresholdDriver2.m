%% Example 2: “Avoid long cross-domain” + HJB solve & plot
clear; close all;

COLORS = [
    0.0000, 0.5370, 0.8410;
    0.9500, 0.4250, 0.1980;
    1.0000, 0.7940, 0.2250;
];

% 1) Define starts & ends
start_pts = [0,0; 0,10; 0,20] * 1/10;
finish_pts = [10,20; 10,0; 10,10] * 1/10;
cars = size(start_pts,1);

% 2) Build xs, xf
xs = reshape([start_pts, 2*pi*rand(cars,1)]', 3*cars,1);
xf = reshape([finish_pts,2*pi*rand(cars,1)]', 3*cars,1);

% 3) Bottleneck assignment
M = zeros(cars);
for i=1:cars
  si = start_pts(i,:);
  for j=1:cars
    fj = finish_pts(j,:);
    M(i,j) = norm(si - fj);
  end
end
M_rank = rank_mat(M);
[z, assignment] = threshold_algorithm(M_rank);
fprintf('Ex2 bottleneck z* = %.4f, assign = [%s]\n',...
        z, num2str(assignment));

% 4) Reorder xf
xf_new = zeros(size(xf));
for i=1:cars
  from = 3*(assignment(i)-1)+1 : 3*assignment(i);
  to   = 3*(i-1)+1 : 3*i;
  xf_new(to) = xf(from);
end
xf = xf_new;

% 5) HJB parameters & solve
W       = 2*ones(1,cars);
d       = 0.125;
T       = 5; dt=0.1; t=0:dt:T;
xC=[]; r=[];
sigma=1; tau=0.24; kappa=1;
max_iter=10000; gd_rate=0.05; tol=1e-3;

[u,x,p,howManyIter] = HJBSolveCollabPlanning(...
    xs,xf,W,d,t,xC,r,sigma,tau,kappa,max_iter,gd_rate,tol);

%% 6) Plot
% 6) Plot + save frames
S = sin(0:2*pi/100:2*pi);
C = cos(0:2*pi/100:2*pi);

figure;
count = 1;
for jj = round(linspace(length(t),1,5))
    clf; hold on;
    for m = 1:length(r)
        fill(xC(1,m)+r(m)*C, xC(2,m)+r(m)*S, 'k', 'EdgeColor','none');
    end
    for i = 1:cars
        % final star
        plot( xf(3*i-2), xf(3*i-1), '*', ...
              'Color',COLORS(i,:), 'MarkerSize',10 );
        % trajectory
        plot( x(3*i-2,jj:end), x(3*i-1,jj:end), ...
              'LineWidth',2, 'Color',COLORS(i,:) );
        % car + collision circle
        drawCar( x(3*i-2,jj), x(3*i-1,jj), ...
                 0.07, 0.04, x(3*i,jj), COLORS(i,:), 1 );
        plot( x(3*i-2,jj)+d*C/2, x(3*i-1,jj)+d*S/2, ...
              '-', 'LineWidth',2, 'Color',[0.6 0.6 0.6] );
    end
    title( sprintf('$t=%.2f$', T - t(jj)), ...
           'Interpreter','latex','FontSize',20 );
    axis([-1.5 2.5 -0.5 2.5]);
    axis off;

    count = count + 1;

    % (optional) pause for rendering if you want to watch it
    pause(0.05);
end


clear;

%% 3 agents in a line
x_init = [  0.0;  0.0;
    -0.5;  0.0;
    -1.0;  0.0 ];

xf  = [  5.0;  5.0;
    4.5;  5.0;
    4.0;  5.0 ];

%% obstacles 
xC = [ 2.5, 3.5, 1.5, 4.5; 
    2.5, 3.0, 4.0, 1.0]; 
r  = [ 0.6, 0.8, 0.5, 0.7 ];

%% params
d = 0.5;
W1 = 0.5;
W2 = 1.2;
T = 20; dt = 0.1;
sig = 1; tau = 0.25/sig;
kap = 0.5; tol = 5e-4;
max_iter = 8000;
rng(20250430);

%% 
[u,x,p,how_many_iter] = SolveHJBFollow(...
    x_init, xf, T, dt, xC, r, d, W1, W2, sig, tau, kap, tol, max_iter);

%% plot
num_agents = 3;
J           = size(x,2);
t_vec       = 0:dt:T;
COLORS      = {[0.9 0 0], [0 0.8 0], [0 0 0.9]};

theta  = linspace(0,2*pi,100);
Nframes = 50;
jList   = round(linspace(J, 2, Nframes));
count   = 1;

figure;
for idx = 1:numel(jList)
    j = jList(idx);
    clf; hold on;

    % draw all obstacles
    for m = 1:length(r)
        fill( xC(1,m)+r(m)*cos(theta), ...
            xC(2,m)+r(m)*sin(theta), ...
            'k', 'EdgeColor','none' );
    end

    % draw each agent
    for i = 1:num_agents
        ind = (2*(i-1)+1):(2*i);
        % final goal
        plot( xf(ind(1)), xf(ind(2)), ...
            'kx','MarkerSize',12,'LineWidth',2 );
        % path tail
        plot( x(ind(1),j:J), x(ind(2),j:J), ...
            '-','LineWidth',2,'Color',COLORS{i} );
        % current position
        plot( x(ind(1),j), x(ind(2),j), ...
            '.','MarkerSize',25,'Color',COLORS{i} );
    end

    axis([-1 6 -1 6]); axis square; axis off;
    % correct elapsed time display:
    title( sprintf('t = %.1f s', (T - t_vec(j))), 'FontSize',16 );

    % save frame
    % filename = sprintf('follow_frame_%02d.png', count);
    % print(gcf, filename, '-dpng');
    % count = count + 1;

    pause(0.1);
end

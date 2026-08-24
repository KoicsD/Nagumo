%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                           %%%
% Date    : 02.02.2026                                             %%%
%******************************************************************%%%
%%%          Hopscotch Method (HS) — CNe / CNe Version           %%%
%%%        Global Index Implementation (2D)                      %%%
%******************************************************************%%%

%% ⚙️ Section 1: Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if numel(dbstack) <= 1
    clc;
end
close all;

load DataForNumericalMethods
load myFile

disp('Start Hopscotch CNe-CNe Method')

Tsim = tfin - t0;

dt_values = zeros(Mh,1);
MaxError  = zeros(Mh,1);
RelativeMaxError = zeros(Mh, 1);
RunTime   = zeros(Mh,1);

U = zeros(N,1);

%% Section 2: Hopscotch CNe-CNe Scheme
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for ih = 1:Mh
    
    %========================================================
    % ⏱️ Time-Step Definition
    %========================================================
    
    dt = Tsim / (2^(ih - 1));
    dt_values(ih,1) = dt;
    
    fprintf('⏳ Hopscotch CNe-CNe iteration %d of %d\n', ih, Mh);
    
    %========================================================
    % 📲 Neighbour and Parameter Functions
    %========================================================
    
    [Neb1, Neb2, Neb3, Neb4] = ...
        NeighbourCalculator(M1, Nx, Nz);
    
    [b, ee, ee1] = ...
        ParametersCalculator(M1, N, dt);
    
    %========================================================
    % 🔧 Initialization
    %========================================================
    
    time = 0;
    step = 0;
    U    = U0;
    
    %========================================================
    % 🧩 Checkerboard Splitting
    %========================================================
    
    even_nodes = [];
    odd_nodes  = [];
    
    for k = 1:N
        i = mod(k-1, Nx) + 1;
        j = floor((k-1)/Nx) + 1;
        
        if mod(i+j,2)==0
            even_nodes = [even_nodes; k];
        else
            odd_nodes  = [odd_nodes; k];
        end
    end
    
    %========================================================
    % ▶️ Time Integration
    %========================================================
    
    tic
    
    while time < Tsim
        
        if (Tsim - time) <= dt
            dt = min(dt, Tsim - time);
            [b, ee, ee1] = ParametersCalculator(M1, N, dt);
        end
        
        step = step + 1;
        
        %----------------------------------------------------
        % Alternating Order
        %----------------------------------------------------
        
        if mod(step,2)==1
            first  = even_nodes;
            second = odd_nodes;
        else
            first  = odd_nodes;
            second = even_nodes;
        end
        
        %----------------------------------------------------
        % STAGE A  (CNe)
        %----------------------------------------------------
        
        U = ConstantNeighbourCalculator_forSubSet(first, ...
                        Border, Node, x0, Nx, Nz, ...
                        Neb1, Neb2, Neb3, Neb4, ...
                        U, ee, ee1, b, ...
                        time, dt, Beta, Gamma, Delta);
        
        
        %----------------------------------------------------
        % STAGE B  (CNe)
        %----------------------------------------------------
        
        U = ConstantNeighbourCalculator_forSubSet(second, ...
                        Border, Node, x0, Nx, Nz, ...
                        Neb1, Neb2, Neb3, Neb4, ...
                        U, ee, ee1, b, ...
                        time, dt, Beta, Gamma, Delta);
        
        
        %----------------------------------------------------
        % Reaction Update
        %----------------------------------------------------
        
        U = U .* (1 + Beta * dt * (1 + Gamma) .* U.^Delta) ...
            ./ (1 + Beta * dt * (U.^(2*Delta) + Gamma));
        
        time = time + dt;

               % ----------------------------------------------------
        % 🔒 Dirichlet Boundary Condition Update
        % ----------------------------------------------------

        Kappa = sqrt(4 * Beta * (1 + Delta));
        Sigma = (Kappa * Delta) / (4 * (1 + Delta));
        v     = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));

        borderNodes = [Border.Left; Border.Right; Border.Lower; Border.Upper; Border.Corners];

        for k = 1:length(borderNodes)
            i   = borderNodes(k);
            x_i = Node.coords(i, 1);

            U(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * ...
                (x_i - v * (time) - x0))))^(1 / Delta);

        end
        
    end
    
    RunTime(ih)  = toc;
    MaxError(ih) = max(abs(U - BenchMarkSolution));
    RelativeMaxError(ih) = MaxError(ih) / max(abs(BenchMarkSolution - U0));
    
end

%% Save & Plot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

save Hopscotch_CNe_CNe
disp('End Hopscotch CNe-CNe')

figure(1)
plot(dt_values, MaxError, ':O', 'LineWidth', 2)
xlabel('Time Step Size \Deltat')
ylabel('Maximum Error ||U - U_{ref}||_\infty')
set(gca,'XScale','log')
set(gca,'YScale','log')
grid on

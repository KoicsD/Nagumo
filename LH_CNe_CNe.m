%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                           %%%
% Date    : 02.02.2026                                             %%%
%******************************************************************%%%
%%%      LeapFrog–Hopscotch Method (LH) — CNe / CNe Version      %%%
%******************************************************************%%%

%% ⚙️ Section 1: Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear;
clc;
close all;

load DataForNumericalMethods
load myFile

disp('Start LeapFrog-Hopscotch CNe-CNe Method')

Tsim = tfin - t0;
Mh   = 18;

dt_values = zeros(Mh,1);
MaxError  = zeros(Mh,1);
RunTime   = zeros(Mh,1);

U = zeros(N,1);

%% Section 2: LeapFrog–Hopscotch CNe-CNe Scheme
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for ih = 1:Mh

    %========================================================
    % ⏱️ Time-Step Definition
    %========================================================

    dt = Tsim / (2^(ih - 1));
    dt_values(ih,1) = dt;

    fprintf('⏳ LeapFrog-Hopscotch iteration %d of %d\n', ih, Mh);

    %========================================================
    % 📲 Neighbour and Parameter Functions
    %========================================================

    [Neb1, Neb2, Neb3, Neb4] = ...
        NeighbourCalculator(M1, Nx, Nz);

    %========================================================
    % 🔧 Initialization
    %========================================================

    time = 0;
    global_step = 0;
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
        end

        dt_quarter = dt/4;
        dt_half = dt/2;
        global_step = global_step + 1;

        %----------------------------------------------------
        % Alternate Starting Parity
        %----------------------------------------------------

        if mod(global_step,2)==1
            first_set  = even_nodes;
            second_set = odd_nodes;
        else
            first_set  = odd_nodes;
            second_set = even_nodes;
        end

        %====================================================
        % 1️⃣ QuarterF STEP  (first_set)
        %====================================================

    
        [b, ee, ee1] = ParametersCalculator(M1, N, dt_quarter);

        U_half = ConstantNeighbourCalculator( ...
            Border, Node, x0, Nx, Nz, ...
            Neb1, Neb2, Neb3, Neb4, ...
            U, ee, ee1, b, ...
            time, dt_quarter, Beta, Gamma, Delta);

        U(first_set) = U_half(first_set);


        %====================================================
        % 2️⃣ Half STEP  (second_set)
        %====================================================

        

        [b, ee, ee1] = ParametersCalculator(M1, N, dt_half);

        U_full = ConstantNeighbourCalculator( ...
            Border, Node, x0, Nx, Nz, ...
            Neb1, Neb2, Neb3, Neb4, ...
            U, ee, ee1, b, ...
            time, dt_half, Beta, Gamma, Delta);

        U(second_set) = U_full(second_set);


        %====================================================
        % 3️⃣ Half STEP  (first_set)
        %====================================================

        U_full = ConstantNeighbourCalculator( ...
            Border, Node, x0, Nx, Nz, ...
            Neb1, Neb2, Neb3, Neb4, ...
            U, ee, ee1, b, ...
            time, dt_half, Beta, Gamma, Delta);

        U(first_set) = U_full(first_set);


        %====================================================
        % 4️⃣ Half STEP  (second_set)
        %====================================================

        U_full = ConstantNeighbourCalculator( ...
            Border, Node, x0, Nx, Nz, ...
            Neb1, Neb2, Neb3, Neb4, ...
            U, ee, ee1, b, ...
            time, dt_half, Beta, Gamma, Delta);

        U(second_set) = U_full(second_set);


        %====================================================
        % 5️⃣ Quarter STEP  (first_set)  — Closing Step
        %====================================================

        [b, ee, ee1] = ParametersCalculator(M1, N, dt_quarter);

        U_half = ConstantNeighbourCalculator( ...
            Border, Node, x0, Nx, Nz, ...
            Neb1, Neb2, Neb3, Neb4, ...
            U, ee, ee1, b, ...
            time, dt_quarter, Beta, Gamma, Delta);

        U(first_set) = U_half(first_set);


        %====================================================
        % Reaction Update
        %====================================================

        U = U .* (1 + Beta * dt * (1 + Gamma) .* U.^Delta) ...
            ./ (1 + Beta * dt * (U.^(2*Delta) + Gamma));


        time = time + dt;

        %====================================================
        % 🔒 Dirichlet Boundary Update
        %====================================================

        Kappa = sqrt(4 * Beta * (1 + Delta));
        Sigma = (Kappa * Delta) / (4 * (1 + Delta));
        v     = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));

        borderNodes = [Border.Left; Border.Right; Border.Corners];

        for k = 1:length(borderNodes)
            i   = borderNodes(k);
            x_i = Node.coords(i, 1);

            U(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * ...
                (x_i - v * (time) - x0))))^(1 / Delta);
        end

    end

    RunTime(ih)  = toc;
    MaxError(ih) = max(abs(U - BenchMarkSolution));

end

%% Save & Plot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

save LeapFrog_Hopscotch_CNe_CNe
disp('End LeapFrog-Hopscotch CNe-CNe')

figure(1)
plot(dt_values, MaxError, ':O', 'LineWidth', 2)
xlabel('Time Step Size \Deltat')
ylabel('Maximum Error ||U - U_{ref}||_\infty')
set(gca,'XScale','log')
set(gca,'YScale','log')
grid on

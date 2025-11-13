% Setup
aoa = [2, 4, 6, 8, 10, 12, 14, 16];
% aoa =  0   ; 
no_of_readings = length(aoa);
Uinf = 20;
c = 0.1;
shifted_col = 40;
n = 256;

r = [(0:(1/(n/2-1)):1)  ones(1,n/2)]';
g = [(0:(1/(n/2-1)):1)  (1:-1/(n/2-1):0)]';
b = [ones(1,n/2)  (1:-1/(n/2-1):0)]';

% redblue = [r g b];

redblue = flipud(brewermap([], 'RdBu'));  % if you have cbrewe
% Load all files into cell array
data = cell(1, no_of_readings);
for i = 1:no_of_readings
    filename = sprintf('Final_dataset/baseline_aoa%d_v20_dt17_jun24_.mat', aoa(i));
    data{i} = load(filename);
end
%%

main_dir = 'POD_Plots';
if ~exist(main_dir, 'dir')
    mkdir(main_dir);
end

% subfolders
mode_dir = fullfile(main_dir, 'Mode_Shapes');
energy_dir = fullfile(main_dir, 'Energy_Plots');

if ~exist(mode_dir, 'dir')
    mkdir(mode_dir);
end
if ~exist(energy_dir, 'dir')
    mkdir(energy_dir);
end


% --- Create output directories ---
gamma_dir = fullfile(main_dir, 'Gamma2_Plots');
Q_dir = fullfile(main_dir, 'Q_Plots');
mhm_dir = fullfile(main_dir, 'MHM_Plots');
if ~exist(gamma_dir, 'dir'), mkdir(gamma_dir); end
if ~exist(Q_dir, 'dir'), mkdir(Q_dir); end
if ~exist(mhm_dir, 'dir'), mkdir(mhm_dir); end

% Storage
u_mean_all   = cell(1,no_of_readings);
v_mean_all   = cell(1,no_of_readings);
energy_all   = cell(1,no_of_readings);
energy_cum_all = cell(1,no_of_readings);
U_all        = cell(1,no_of_readings);

% Loop over AOAs
for i = 1:no_of_readings
    fprintf('Processing AOA = %d\n', aoa(i));

    % Extract cell arrays
    u_vals = data{i}.u_original;   % cell array (time snapshots)
    v_vals = data{i}.v_original;   % cell array
    x_vals = data{i}.x;
    y_vals = data{i}.y;
    no_timeframes = length(u_vals);
    u0 = u_vals{1};   % one snapshot
    [ny,nx] = size(u0);

    % Convert to 3D arrays
    u = zeros(ny,nx,no_timeframes);
    v = zeros(ny,nx,no_timeframes);
    for t = 1:no_timeframes
        u(:,:,t) = u_vals{t};
        v(:,:,t) = v_vals{t};
    end

    % Grid
    x_coordinate = x_vals{1};
    y_coordinate = y_vals{1};


    x_coordinate = x_coordinate - x_coordinate(:,1);

    [ny,nx,nt] = size(u);

    % Mean flow
    u_mean = mean(u,3);
    v_mean = mean(v,3);
    
    u_mean_all{i} = u_mean;
    v_mean_all{i} = v_mean;

    % Non-dimensional
    x_c = x_coordinate/c; 
    y_c = y_coordinate/c;
    u_mean_nd = u_mean/Uinf; 

    % =================================================================
    % %%% START: Vortex Identification using Q-Criterion %%%
    % =================================================================
    fprintf('--- Starting Vortex Identification for AOA = %d ---\n', aoa(i));

    vortex_dir = fullfile(main_dir, sprintf('Vortex_ID_AOA_%d', aoa(i)));
    if ~exist(vortex_dir, 'dir')
        mkdir(vortex_dir);
    end

    
    dx = mean(diff(x_coordinate(1,:)));
    dy = mean(diff(y_coordinate(:,1)));

    % 2. Calculating velocity gradients using central differences
    [ux, uy] = gradient(u_mean, dx, dy);
    [vx, vy] = gradient(v_mean, dx, dy);

    % 3. Q-criterion field for 2D flow
    Q = -0.5 * (ux.^2 + vy.^2) - (uy .* vx);

    % 4. Mean Vorticity 
    Vorticity = vx - uy ; 
    Normalized_vorticity = (Vorticity .* c )/ Uinf ;

    % 4. Visualize the results
    figure('Visible', 'off', 'Position', [100 100 1200 500]);
    hold on; box on;
    Q_vortices = Normalized_vorticity;
    Q_vortices(Q <= 0) = NaN; % Keep only positive Q values

    contourf(x_c, y_c, flipud(Q_vortices), 50, 'LineColor', 'none');
  
    skip = 5; % Plot every 5th vector
    x_sub = x_c(1:skip:end, 1:skip:end);
    y_sub = y_c(1:skip:end, 1:skip:end);
    u_sub = u_mean(1:skip:end, 1:skip:end) / Uinf;
    v_sub = v_mean(1:skip:end, 1:skip:end) / Uinf;
 
    quiver(x_sub, flipud(y_sub), u_sub, v_sub, 'k', 'AutoScaleFactor', 1.5);

    axis equal tight;
    colorbar;
    % Symmetric color map with white at zero
    colormap(whiteCenteredColormap('RdBu', 256));
    max_val = 0.5* max(abs(Q_vortices(:)), [], 'omitnan');
    clim([-max_val max_val]);
    xlabel('x/c');
    ylabel('y/c');
    title(sprintf('Q-Criterion and Velocity Vectors, AOA = %d^{\\circ}', aoa(i)));
   
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 12);
    exportgraphics(gcf, fullfile(Q_dir, sprintf('Q_Criterion for AOA_%d.png', aoa(i))), 'Resolution', 300);
    close(gcf);
    % exportgraphics(gcf, filename, 'Resolution', 150);
    % close(gcf);
    fprintf('--- Finished Vortex Identification for AOA = %d ---\n', aoa(i));
    % =================================================================
    % %%% END: Vortex Identification %%%
    % =================================================================

    % =================================================================
    % %%% START: Gamma-2 Criterion %%%
    % =================================================================
    fprintf('--- Calculating Gamma-2 Criterion for AOA = %d ---\n', aoa(i));
    
    Gamma2_field = zeros(ny, nx);
    P_vec = [dx, dy];  % Approximate vector components for PM
    
    %starting from  2 to n-1 to able to have sorrounding neighbours
    for idx = 2:ny-1
        for j = 2:nx-1
            
            neighbors_u = [u_mean(idx-1, j-1), u_mean(idx-1, j), u_mean(idx-1, j+1), ...
                           u_mean(idx,   j-1),                   u_mean(idx,   j+1), ...
                           u_mean(idx+1, j-1), u_mean(idx+1, j), u_mean(idx+1, j+1)];
            neighbors_v = [v_mean(idx-1, j-1), v_mean(idx-1, j), v_mean(idx-1, j+1), ...
                           v_mean(idx,   j-1),                   v_mean(idx,   j+1), ...
                           v_mean(idx+1, j-1), v_mean(idx+1, j), v_mean(idx+1, j+1)];
    
            % Calculating UP: average velocity in S 
            UP_u = mean(neighbors_u, 'omitnan');
            UP_v = mean(neighbors_v, 'omitnan');
    
            % Defining the 8 neighbors (M) in S
            M_points = [idx-1, idx-1; idx-1, j; idx-1, j+1; ...
                        idx,   j-1;           idx,   j+1; ...
                        idx+1, j-1; idx+1, j; idx+1, j+1];
            
            gamma2_sum = 0;
            N = 8; 
    
            for k = 1:N
                M_i = M_points(k, 1);
                M_j = M_points(k, 2);
    
                % PM: Vector from P to M
                PM = [x_coordinate(M_i, M_j) - x_coordinate(idx, j), ...
                      y_coordinate(M_i, M_j) - y_coordinate(idx, j)];
    
                % UM: Velocity at M
                UM = [u_mean(M_i, M_j), v_mean(M_i, M_j)];
                
                % (UM - UP)
                UM_minus_UP = [UM(1) - UP_u, UM(2) - UP_v];
    
                % 2D cross product: (PM x (UM-UP))
                cross_prod_z = PM(1) * UM_minus_UP(2) - PM(2) * UM_minus_UP(1);
                
                % Denominator from Eq. (3)
                denom = norm(PM) * norm(UM_minus_UP);
    
                if denom > 1e-6 % Avoid division by zero
                    gamma2_sum = gamma2_sum + (cross_prod_z / denom);
                end
            end
            Gamma2_field(idx, j) = gamma2_sum / N;
        end
    end
    
    % --- Visualize Gamma-2 ---
    figure('Visible', 'off', 'Position', [100 100 1200 600]);
    hold on; box on;
    
    % The paper suggests thresholding [cite: 623]
    max_G = max(abs(Gamma2_field(:)));
    threshold =  0.6 * max_G; % 50% threshold
    Gamma2_plot = Gamma2_field;
    % Gamma2_plot(abs(Gamma2_plot) < threshold) = NaN; % Mask weak values
    Gamma_vorticity = Normalized_vorticity; 
    Gamma_vorticity(abs(Gamma2_plot) < threshold) = NaN;
    
    contourf(x_c, y_c, flipud(Gamma_vorticity) , 50, 'LineColor', 'none');
    skip = 10;
    scale = 1.5;
    quiver(x_sub, flipud(y_sub), u_sub, v_sub, 'k', 'AutoScaleFactor', 1.5); % Use a helper for quiver
    axis equal tight;
    h = colorbar;
    ylabel(h, '\Gamma_2');
    colormap(whiteCenteredColormap('RdBu', 256)); % Assumes 'redblue' is defined
    max_val = 0.5* max(abs(Gamma_vorticity(:)), [], 'omitnan');
    clim([-max_val max_val]);
    % clim([-max_G max_G]);
    title(sprintf('\\Gamma_2 Criterion, AOA = %d^{\\circ}', aoa(i)));
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 12);
    exportgraphics(gcf, fullfile(gamma_dir, sprintf('Gamma2_AOA_%d.png', aoa(i))), 'Resolution', 300);
    close(gcf);
    
    % =================================================================
    % %%% END: Gamma-2 Criterion %%%
    % =================================================================

    

    %% POD Part (IGNORE THIS PART) POD CODE IN ANOTHER FILE 
    % u_fluc = u - u_mean;
    % 
    % mask = ~isnan(u_mean);        % size (ny × nx), 1 where valid velocity exists
    % valid_idx = find(mask(:));    % indices of valid points (vector)
    % npts = length(valid_idx);     % number of valid spatial points
    % 
    % X = zeros(npts, nt);
    % for t = 1:nt
    %     frame = u_fluc(:,:,t);             % snapshot at time t
    %     X(:,t) = frame(valid_idx);  % taking only valid points
    % end
    % 
    % % Doing POD 
    % [U,S,V] = svd(X,'econ');
    % U_all{i} = U;
    % 
    % % Energy
    % energy = diag(S).^2;
    % energy_norm = energy/sum(energy);
    % energy_cum  = cumsum(energy_norm);
    % energy_all{i} = energy_norm;
    % energy_cum_all{i} = energy_cum;
    % 
    % % === POD Energy Plot (publication-style) ===
    % figure; hold on; box on; grid on;
    % 
    % % Convert to percentage
    % energy_norm_pct = 100 * energy_norm;  
    % energy_cum_pct  = 100 * energy_cum;   
    % 
    % % --- Left axis: relative energy (Er%) ---
    % yyaxis left
    % plot(1:length(energy_norm_pct), energy_norm_pct, 'k-', 'LineWidth', 1); hold on;
    % plot(1:length(energy_norm_pct), energy_norm_pct, 'ko', ...
    %     'MarkerFaceColor', 'k', 'MarkerSize', 2, 'LineWidth', 1.2);
    % ylabel('$E_r~(\%)$', 'Interpreter', 'latex', 'FontSize', 14);
    % ylim([0, ceil(max(energy_norm_pct)*1.1)]);
    % set(gca, 'YColor', 'k');
    % 
    % % --- Right axis: cumulative energy (Ec%) ---
    % yyaxis right
    % plot(1:length(energy_cum_pct), energy_cum_pct, 'k-', 'LineWidth', 1); hold on;
    % plot(1:length(energy_cum_pct), energy_cum_pct, 'ko-', ...
    %     'MarkerFaceColor', 'none', 'MarkerSize', 2, 'LineWidth', 1.2);
    % ylabel('$E_c~(\%)$', 'Interpreter', 'latex', 'FontSize', 14);
    % ylim([0, 100]);
    % xlim([0,100]) ;
    % set(gca, 'YColor', 'k');
    % 
    % % --- Common axes and title ---
    % xlabel('Mode', 'FontSize', 14);
    % title(sprintf('aoa %d°', aoa(i)), 'FontWeight', 'bold', 'FontSize', 14);
    % 
    % % --- Formatting for journal look ---
    % ax = gca;
    % ax.FontName = 'Times New Roman';
    % ax.FontSize = 12;
    % ax.GridLineStyle = '-';
    % ax.GridAlpha = 0.3;
    % ax.LineWidth = 1;
    % ax.Box = 'on';
    % ax.XMinorGrid = 'on';
    % ax.YMinorGrid = 'on';
    % ax.XGrid = 'on';
    % ax.YGrid = 'on';
    % 
    % % Optional: fine-tune tick labels
    % ax.YAxis(1).Color = 'k';
    % ax.YAxis(2).Color = 'k';
    % saveas(gcf, fullfile(energy_dir, sprintf('Energy_Plot_AOA_%d.png', aoa(i))));
    % close(gcf);
    % 
    % % Plot first 3 POD modes
    % 
    % % % for k = 1:6
    % % %     mode_k = nan(size(mask));     % initialize full grid with NaN
    % % %     mode_k(valid_idx) = U(:,k); 
    % % %     mode_k = reshape(mode_k,ny,nx); % put POD values at valid points
    % % %     subplot(3,2,k);
    % % %     contourf(x_c,y_c,flipud(mode_k),40,'LineColor','none');
    % % %     axis equal tight; colorbar;
    % % %     title(sprintf('AOA = %d° : POD Mode %d', aoa(i), k));
    % % %     xlabel('x/c'); ylabel('y/c');
    % % % end
    % % 
    % n = 256;
    % r = [(0:(1/(n/2-1)):1)  ones(1,n/2)]';
    % g = [(0:(1/(n/2-1)):1)  (1:-1/(n/2-1):0)]';
    % b = [ones(1,n/2)  (1:-1/(n/2-1):0)]';
    % redblue = [r g b];
    % 
    % % figure('Units', 'inches', 'Position', [0 0 16 12])
    % % for k = 1:9
    % %     mode_k = nan(size(mask));
    % %     mode_k(valid_idx) = U(:,k);
    % %     subplot(3,3,k);
    % %     contourf(x_c, y_c, flipud(mode_k), 40, 'LineColor', 'none');
    % %     axis equal tight;
    % %     colormap(redblue);
    % %     clim([-max(abs(mode_k(:))) max(abs(mode_k(:)))]); % symmetric about zero
    % %     title(sprintf('AOA = %d° : POD Mode %d', aoa(i), k), 'FontWeight', 'bold');
    % %     xlabel('x/c'); ylabel('y/c');  
    % %     xticks(0:0.3:1.8); 
    % %     xlim([0 ,1.85])
    % %     filename = sprintf('AOA_%d_Mode_Shapes.png', aoa(i));
    % % end
    % % % saveas(gcf, fullfile(mode_dir, filename));
    % % h = colorbar('Position',[0.92 0.1 0.02 0.8]);
    % % ylabel(h, '\phi_u', 'FontWeight','bold', 'FontSize',12);
    % % colormap(redblue);
    % % exportgraphics(gcf, fullfile(mode_dir, sprintf('AOA_%d_Mode_Shapes_Velocity.png', aoa(i))), 'Resolution', 300);
    % % close(gcf);
    % 
    % %%%%%%%%% CHECK FOR CONSISTENT STACKING AND UNSTACKING ################
    % 
    % % % original first snapshot (full grid)
    % % orig = u_fluc(:,:,1);
    % % 
    % % % stacked column used in X
    % % x_col = X(:,1);                 % npts x 1
    % % 
    % % % unstack back to full grid
    % % rec_grid = nan(ny*nx,1);
    % % rec_grid(valid_idx) = x_col;    
    % % rec_grid = reshape(rec_grid, ny, nx);
    % % 
    % % % Compare only at valid points
    % % orig_vec = orig(valid_idx);
    % % rec_vec  = rec_grid(valid_idx);
    % % 
    % % max_abs_diff = max(abs(orig_vec - rec_vec));
    % % rms_diff = sqrt(mean((orig_vec - rec_vec).^2));
    % % 
    % % fprintf('Stack/unstack check (column-snapshot): max abs diff = %.3e, RMS diff = %.3e\n', ...
    % %         max_abs_diff, rms_diff);

end


%%   

function cmap = whiteCenteredColormap(scheme, n)

    if nargin < 2
        n = 256;
    end

    % Base diverging colormap (flipped so red = positive, blue = negative)
    cmap = flipud(brewermap(n, scheme));

    % Find midpoint
    mid = round(n/2);

    % --- Option 1: Strong white center (neutral band) ---
    % cmap(mid-2:mid+2, :) = repmat([1 1 1], 5, 1);

    % --- Option 2: Smooth white blending (preferred for scientific plots) ---
    for j = -3:3
        idx = mid + j;
        if idx >= 1 && idx <= n
            alpha = (j + 3) / 6;  % smooth fade
            cmap(idx, :) = (1 - alpha) * cmap(mid-4,:) + alpha * cmap(mid+4,:);
        end
    end
    cmap(mid, :) = [1 1 1]; % ensure exact white center

end
%%
% --- Helper function for plotting a downsampled quiver plot ---
function quiver_plot(x, y, u, v, skip, scale)
    % x, y: Full coordinate grids
    % u, v: Full velocity fields
    % skip: Plot every 'skip'-th vector (e.g., 5)
    % scale: Arrow 'AutoScaleFactor' (e.g., 1.5)

    % Subsample the grid and velocity data
    x_sub = x(1:skip:end, 1:skip:end);
    y_sub = y(1:skip:end, 1:skip:end);
    u_sub = u(1:skip:end, 1:skip:end);
    v_sub = v(1:skip:end, 1:skip:end);

    % Plot the quiver
    quiver(x_sub, y_sub, u_sub, v_sub, 'k', 'AutoScaleFactor', scale);
end

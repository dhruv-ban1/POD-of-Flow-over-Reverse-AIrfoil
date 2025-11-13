% Setup
aoa = [2, 4, 6, 8, 10, 12, 14, 16];
% aoa =  0   ; 
no_of_readings = length(aoa);
Uinf = 20;
c = 0.1;
shifted_col = 40;


% Load all files into cell array
data = cell(1, no_of_readings);
for i = 1:no_of_readings
    filename = sprintf('Final_dataset/baseline_aoa%d_v20_dt17_jun24_.mat', aoa(i));
    data{i} = load(filename);
end
%%

main_dir = 'Final_POD_Plots';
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

    % Crop domain
    % u = u(:, , :);
    % v = v(:, shifted_col:end, :);
    % x_coordinate = x_coordinate(:, shifted_col:end);
    % y_coordinate = y_coordinate(:, shifted_col:end);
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

    %% -- POD --
    u_fluc = u - u_mean;

    mask = ~isnan(u_mean);        % size (ny × nx), 1 where valid velocity exists
    valid_idx = find(mask(:));    % indices of valid points (vector)
    npts = length(valid_idx);     % number of valid spatial points

    X = zeros(npts, nt);
    for t = 1:nt
        frame = u_fluc(:,:,t);             % snapshot at time t
        X(:,t) = frame(valid_idx);  % taking only valid points
    end

    % Doing POD 
    [U,S,V] = svd(X,'econ');
    U_all{i} = U;

    % Energy
    energy = diag(S).^2;
    energy_norm = energy/sum(energy);
    energy_cum  = cumsum(energy_norm);
    energy_all{i} = energy_norm;
    energy_cum_all{i} = energy_cum;

    % === POD Energy Plot (publication-style) ===
    figure; hold on; box on; grid on;
    
    % Convert to percentage
    energy_norm_pct = 100 * energy_norm;  
    energy_cum_pct  = 100 * energy_cum;   
    
    % --- Left axis: relative energy (Er%) ---
    yyaxis left
    plot(1:length(energy_norm_pct), energy_norm_pct, 'k-', 'LineWidth', 1); hold on;
    idx = 1:5:length(energy_norm_pct); 
    plot(idx, energy_norm_pct(idx), 'ko', ...
        'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k', 'MarkerSize', 5, 'LineWidth', 1.2);
    ylabel('$E_r~(\%)$', 'Interpreter', 'latex', 'FontSize', 14);
    ylim([0, 30]);
    set(gca, 'YColor', 'k');
    
    % --- Right axis: cumulative energy (Ec%) ---
    yyaxis right
    plot(1:length(energy_cum_pct), energy_cum_pct, 'k-', 'LineWidth', 1); hold on;
    idx = 1:5:length(energy_cum_pct); 
    plot(idx, energy_cum_pct(idx), 'ko', ...
        'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'none', 'MarkerSize', 5, 'LineWidth', 1.2);
    ylabel('$E_c~(\%)$', 'Interpreter', 'latex', 'FontSize', 14);
    ylim([0, 100]);
    xlim([0, 100]);
    set(gca, 'YColor', 'k');

    
    % --- Common axes and title ---
    xlabel('Mode', 'FontSize', 14);
    title(sprintf('aoa %d°', aoa(i)), 'FontWeight', 'bold', 'FontSize', 14);
    
    % --- Formatting for journal look ---
    ax = gca;
    ax.FontName = 'Times New Roman';
    ax.FontSize = 12;
    ax.GridLineStyle = '-';
    ax.GridAlpha = 0.3;
    ax.LineWidth = 1;
    ax.Box = 'on';
    ax.XMinorGrid = 'on';
    ax.YMinorGrid = 'on';
    ax.XGrid = 'on';
    ax.YGrid = 'on';
    
    % Optional: fine-tune tick labels
    ax.YAxis(1).Color = 'k';
    ax.YAxis(2).Color = 'k';
    saveas(gcf, fullfile(energy_dir, sprintf('Energy_Plot_AOA_%d.png', aoa(i))));
    close(gcf);

    % Plot first 3 POD modes
   
    % % for k = 1:6
    % %     mode_k = nan(size(mask));     % initialize full grid with NaN
    % %     mode_k(valid_idx) = U(:,k); 
    % %     mode_k = reshape(mode_k,ny,nx); % put POD values at valid points
    % %     subplot(3,2,k);
    % %     contourf(x_c,y_c,flipud(mode_k),40,'LineColor','none');
    % %     axis equal tight; colorbar;
    % %     title(sprintf('AOA = %d° : POD Mode %d', aoa(i), k));
    % %     xlabel('x/c'); ylabel('y/c');
    % % end
    % 
    n = 256;
    % redblue = [r g b];
    redblue = brewermap(256 , '*RdBu'); 

    figure('Units', 'inches', 'Position', [0 0 16 12])
    for k = 1:9
        mode_k = nan(size(mask));
        mode_k(valid_idx) = U(:,k);
        subplot(3,3,k);
        contourf(x_c, y_c, flipud(mode_k), 40, 'LineColor', 'none');
        axis equal tight;
        colormap(flipud(redblue));
        clim([-max(abs(mode_k(:))) max(abs(mode_k(:)))]); % symmetric about zero
        title(sprintf('AOA = %d° : POD Mode %d', aoa(i), k), 'FontWeight', 'bold');
        xlabel('x/c'); ylabel('y/c');  
        xticks(0:0.3:1.8); 
        xlim([0 ,1.85])
        filename = sprintf('AOA_%d_Mode_Shapes.png', aoa(i));
    end
    % saveas(gcf, fullfile(mode_dir, filename));
    h = colorbar('Position',[0.92 0.1 0.02 0.8]);
    ylabel(h, '\phi_u', 'FontWeight','bold', 'FontSize',12);
    colormap(redblue);
    exportgraphics(gcf, fullfile(mode_dir, sprintf('AOA_%d_Mode_Shapes_Velocity.png', aoa(i))), 'Resolution', 300);
    close(gcf);

    %%%%%%%%% CHECK FOR CONSISTENT STACKING AND UNSTACKING ################
    
    % original first snapshot (full grid)
    orig = u_fluc(:,:,1);
    
    % stacked column used in X
    x_col = X(:,1);                 % npts x 1
    
    % unstack back to full grid
    rec_grid = nan(ny*nx,1);
    rec_grid(valid_idx) = x_col;    
    rec_grid = reshape(rec_grid, ny, nx);
    
    % Compare only at valid points
    orig_vec = orig(valid_idx);
    rec_vec  = rec_grid(valid_idx);
    
    max_abs_diff = max(abs(orig_vec - rec_vec));
    rms_diff = sqrt(mean((orig_vec - rec_vec).^2));
    
    fprintf('Stack/unstack check (column-snapshot): max abs diff = %.3e, RMS diff = %.3e\n', ...
            max_abs_diff, rms_diff);

end


%%   

figure;
hold on; box on; grid on;
line_styles = {'-', '--', ':', '-.', '-', '--', ':', '-.'};
colors = lines(length(aoa));  

for i = 1:length(aoa)
    modes = 1:length(energy_cum_all{i}); 
    style_idx = mod(i-1, length(line_styles)) + 1;

    plot(modes, 100*energy_cum_all{i}, 'LineWidth', 1.5, ...
         'Color', colors(i,:),'LineStyle', line_styles{style_idx}, ...
         'DisplayName', sprintf('aoa %d', aoa(i)));
end

xlabel('Mode', 'Interpreter', 'latex', 'FontSize', 14)
ylabel('$E_c (\%)$', 'Interpreter', 'latex', 'FontSize', 14)
title('\textbf{Comparative Cumulative Energy}', 'Interpreter', 'latex', 'FontSize', 16)
xlim([0, 102])
ylim([0, 105])
legend('show', 'Interpreter', 'latex', 'FontSize', 12)
set(gca, 'FontName', 'Times', 'FontSize', 12, 'GridLineStyle', ':')
grid on;
hold off;
saveas(gcf, fullfile(energy_dir, sprintf('Comparative_Energy_Plot.png')));
close(gcf);

%%
figure;
hold on; box on; grid on;

colors = lines(length(aoa));  
line_styles = {'-', '--', ':', '-.', '-', '--', ':', '-.'};
for i = 1:length(aoa)
    modes = 1:length(energy_all{i}); 
    style_idx = mod(i-1, length(line_styles)) + 1;
    plot(modes, 100*energy_all{i}, 'LineWidth', 1.5, ...
         'Color', colors(i,:), 'LineStyle', line_styles{style_idx},...
         'DisplayName', sprintf('aoa %d', aoa(i)));
end

xlabel('Mode', 'Interpreter', 'latex', 'FontSize', 14)
ylabel('$E_r (\%)$', 'Interpreter', 'latex', 'FontSize', 14)
title('\textbf{Comparative Relative Energy}', 'Interpreter', 'latex', 'FontSize', 16)
xlim([0, 20])
ylim([0, 30])
legend('show', 'Interpreter', 'latex', 'FontSize', 12)
set(gca, 'FontName', 'Times', 'FontSize', 12, 'GridLineStyle', ':')
grid on;
hold off;
saveas(gcf, fullfile(energy_dir, sprintf('Relative_Energy_Plot.png')));
close(gcf);


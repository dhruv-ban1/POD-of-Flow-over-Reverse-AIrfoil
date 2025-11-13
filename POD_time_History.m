
%% --- Time History of POD modes Visualization ---

aoa = 2; 
Uinf = 20;
c = 0.1;
shifted_col = 40;

filename = sprintf('Final_dataset/baseline_aoa%d_v20_dt17_jun24_.mat', aoa);
data = load(filename);

u_vals = data.u_original;
v_vals = data.v_original;
x_vals = data.x;
y_vals = data.y;

no_timeframes = length(u_vals);
u0 = u_vals{1};

[ny, nx] = size(u0);
u = zeros(ny, nx, no_timeframes);
v = zeros(ny, nx, no_timeframes);

for t = 1:no_timeframes
    u(:,:,t) = u_vals{t};
    v(:,:,t) = v_vals{t};
end

x_coordinate = x_vals{1};
y_coordinate = y_vals{1};
x_coordinate = x_coordinate - x_coordinate(:,1);

[ny, nx, nt] = size(u);

main_dir = 'POD_mode_time_history';
if ~exist(main_dir, 'dir')
    mkdir(main_dir);
end

% subfolders
mode_dir = fullfile(main_dir, 'Mode_visualization');

if ~exist(mode_dir, 'dir')
    mkdir(mode_dir);
end

%% --- Mean Flow and Fluctuations ---
u_mean = mean(u,3);
v_mean = mean(v,3);
u_fluc = u - u_mean;

%% --- Grid normalization ---
x_c = x_coordinate / c;
y_c = y_coordinate / c;

%% --- Masking invalid regions ---
mask = ~isnan(u_mean);
valid_idx = find(mask(:));
npts = length(valid_idx);

%% --- Snapshot matrix for u-component ---
X = zeros(npts, nt);
for t = 1:nt
    frame = u_fluc(:,:,t);
    X(:,t) = frame(valid_idx);
end

%% --- SVD for POD ---
[U, S, V] = svd(X, 'econ');

%% --- Energy content ---
energy = diag(S).^2;
energy_norm = energy / sum(energy);
energy_cum = cumsum(energy_norm);

%% --- Visualization with White NaN Region & Zero-Velocity Contour ---
r = 9;
X_recons = U(:,1:r) * S(1:r,1:r) * V(:,1:r)';

% Computing global color range for all frames
cl = max(abs(X_recons(:))) * 0.9;

% Baseflow vectorized
u_mean_vec = u_mean(valid_idx);

nColors = 256;
cmap = turbo(nColors);

% Setting NaNs (masked areas) to white
cmap_nan = [1 1 1];
cmap = [cmap_nan; cmap];  % adds white at the end for NaNs

% === Initialize Figure ===
figure('Position',[100 100 1200 800],'Color','w');
tiledlayout(3,3,'Padding','compact','TileSpacing','compact');

ax = gobjects(r,1);
img = gobjects(r,1);
zero_line = gobjects(r,1);   % to store contour handles for zero velocity

for k = 1:r
    ax(k) = nexttile(k);

    % First frame = mean_flow + mode contribution
    mode_field = nan(size(mask));
    mode_field(valid_idx) = u_mean_vec + U(:,k) * (S(k,k)) * V(1,k);

    % Masked values (NaN → map index = end of colormap)
    img(k) = imagesc(x_c(1,:), flipud(y_c(:,1)), mode_field);
    set(ax(k),'YDir','normal');
    axis(ax(k),'equal','tight');
    title(ax(k), sprintf('Baseline + Mode %d', k), 'FontWeight','bold','FontSize',11);
    xlabel(ax(k),'x/c'); ylabel(ax(k),'y/c');
    
    % Adding white-line zero-velocity contour
    hold(ax(k),'on');
    [C,h] = contour(ax(k), x_c, flipud(y_c), mode_field , [0 0], ...
                    'LineColor','w','LineWidth',1.2);
    zero_line(k) = h;
    colorbar;
    colormap(ax(k), cmap);
    clim(ax(k), [-cl cl]);
end

sgtitle(sprintf('AOA = %d° | POD Modes (Mean + Mode Contribution)', aoa), ...
    'FontSize', 14, 'FontWeight','bold');

drawnow;

%% --- Animate Over Time ---
outputFile = fullfile(mode_dir, sprintf('POD_AOA%d_Modes.mp4', aoa));
v = VideoWriter(outputFile, 'MPEG-4');
v.FrameRate = 8;   % 
open(v);

fprintf('\nSaving animation to: %s\n', outputFile);

for t = 1:nt
    for k = 1:r
        mode_field = nan(size(mask));
        mode_field(valid_idx) = u_mean_vec + U(:,k) * (S(k,k)) * V(t,k);

        % Update image
        img(k).CData = mode_field;

        % Update zero-velocity contour
        delete(zero_line(k)); % remove old contour
        hold(ax(k),'on');
        [~,h] = contour(ax(k), x_c, flipud(y_c), mode_field, [0 0], ...
                        'LineColor','w','LineWidth',1.2);
        zero_line(k) = h;
    end
    
    drawnow limitrate nocallbacks;

    % Capture and save frame
    frame = getframe(gcf);
    writeVideo(v, frame);
end

% ✅ Finalize the file properly
close(v);

fprintf('✅ Animation saved successfully at:\n%s\n', outputFile);


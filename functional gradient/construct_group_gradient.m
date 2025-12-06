%% Computate group gradient
%% 2024.12.27

% read sublist
fileID = fopen('/home/Desktop/data/termlist.txt', 'r');
if fileID == -1
    error('Cannot open the file！');
end

subjects = textscan(fileID, '%s');
subjects = subjects{1};
fclose(fileID);

fprintf('The list of subjects IDs: \n');
disp(subjects);
fprintf('Total number of subjects: %d\n', length(subjects));

% Set the paths for input data and output data
input_dir = '/home/Desktop/data/input/';

% Initialize the function connection matrix
%matrix_size = 13947; % Actual size
%total_correlation_matrix = zeros(matrix_size, matrix_size); 

% load ROI mask
roi_file = '/home/Desktop/data/mask/resliced_mask.nii.gz';
roi_mask = load_untouch_nii(roi_file);
mask_data = roi_mask.img;

% Find the indices of the voxels in the mask
mask_idx = find(mask_data > 0);

% Get the spatial coordinates of voxels
[X_dim, Y_dim, Z_dim] = size(mask_data);
[mask_x, mask_y, mask_z] = ind2sub([X_dim, Y_dim, Z_dim], mask_idx);
voxel_coords = [mask_x, mask_y, mask_z]';

% Initialize the total Fisher Z matrix
total_fisherz_matrix = zeros(length(mask_idx));  

% Process each participant
for i = 1:length(subjects)
    subject = subjects{i};
    subject_folder = fullfile(input_dir, ['sub-' subject]);
    fmri_file = fullfile(subject_folder, 'fmri_resliced.nii.gz');
    
    fprintf('Start processing the subjects %s...\n', subject);
    
    % load 4D fMRI data
    nii = load_untouch_nii(fmri_file); 
    fmri_data = nii.img; 
    
    % get the dimension of fMRI
    [X, Y, Z, T] = size(fmri_data);

    % reshape fMRI to [voxels × volumes] matrix
    fmri_2d = reshape(fmri_data, [], T);

    % extract time series of ROI
    voxel_ts = fmri_2d(mask_idx, :);

    fprintf('number of voxels: %d\n', size(voxel_ts, 1));
    fprintf('number of timespoints: %d\n', size(voxel_ts, 2));

    % transpose matrix
    voxel_ts_transposed = voxel_ts';

    % computaion correlation
    correlation_matrix = corr(voxel_ts_transposed);

    % Fisher Z transform
    fisherz_matrix = atanh(correlation_matrix);  % atanh = Fisher Z transform

    fprintf('Fisher Z correlation matrix done, dimension: [%d, %d]\n', size(fisherz_matrix, 1), size(fisherz_matrix, 2));
    
    % accumulate Fisher Z matrices
    total_fisherz_matrix = total_fisherz_matrix + fisherz_matrix;


    fprintf('Complete the processing of subject %s ！\n', subject);
end

% Average Fisher Z matrix
average_fisherz_matrix = total_fisherz_matrix / length(subjects);
fprintf('average Fisher Z functional connection matrix has been calculated successfully! \n\n');

gm = GradientMaps('kernel','cs','approach','dm','n_components',2);
gm = gm.fit(z, sparsity=90);

save('group_gradient.mat',"gm");

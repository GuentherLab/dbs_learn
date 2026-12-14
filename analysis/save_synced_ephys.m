%% Top-level script for saving master-aligned (CED time) FieldTrip ephys files
clear;
clc;

op.sub = 'sap022';
op.ses = 'stut';
paths = setpaths_dbs_learn(op);

op.ephys_to_align_dir     = paths.src_dbs;
op.ephys_aligned_dir      = paths.fieldtrip;
op.ephys_to_align_varname = 'PCP';
op.paths                  = paths; % saved into the new FieldTrip file

% Input runs table (.xlsx, .tsv, or MATLAB table variable)
runs_in = paths.runs;

[sync_summary, op_out] = save_synced_ephys_(runs_in, op);


function [summary_tbl, op] = save_synced_ephys_(runs_in, op)
% SAVE_SYNCED_EPHYS_  Export FieldTrip ephys files with time aligned to master clock.
%
%   [summary_tbl, op] = save_synced_ephys_(runs_in, op)
%
%   Inputs
%     runs_in - Path to runs table (.tsv or .xlsx) or a MATLAB table with columns:
%               'task', 'run', and 'ephys_file'.
%     op      - Options struct with fields:
%                 .sub                    - Subject ID (e.g., 'sap022') [required]
%                 .ses                    - Session ID (e.g., 'stut')   [required]
%                 .ephys_to_align_dir     - Dir containing unaligned ephys .mat files
%                                           and immediate subdirectories (1 level deep)
%                 .ephys_aligned_dir      - Output dir for aligned FieldTrip .mat files
%                 .ephys_to_align_varname - Struct variable name in source .mat holding
%                                           FieldTrip .data struct (default: 'PCP')
%                 .paths                  - Optional paths struct to store inside saved op
%
%   Outputs
%     summary_tbl - Table summarizing status, source file, and saved output per row.
%     op          - Options struct with defaults populated (.task and .run removed after loop).

    %% 1. Parse and validate options
    if nargin < 2 || isempty(op)
        op = struct();
    end

    assert(isfield(op, 'sub') && ~isempty(op.sub), 'save_synced_ephys:MissingSub', ...
        'op.sub must be specified.');
    assert(isfield(op, 'ses') && ~isempty(op.ses), 'save_synced_ephys:MissingSes', ...
        'op.ses must be specified.');
    op.sub = char(op.sub);
    op.ses = char(op.ses);

    if ~isfield(op, 'ephys_to_align_varname') || isempty(op.ephys_to_align_varname)
        op.ephys_to_align_varname = 'PCP';
    end
    op.ephys_to_align_varname = char(op.ephys_to_align_varname);

    % Resolve directories
    if (~isfield(op, 'ephys_to_align_dir') || isempty(op.ephys_to_align_dir)) && ...
            isfield(op, 'paths') && isfield(op.paths, 'src_dbs')
        op.ephys_to_align_dir = op.paths.src_dbs;
    end
    assert(isfield(op, 'ephys_to_align_dir') && exist(op.ephys_to_align_dir, 'dir') == 7, ...
        'save_synced_ephys:MissingInputDir', ...
        'op.ephys_to_align_dir does not exist or was not provided.');
    op.ephys_to_align_dir = char(op.ephys_to_align_dir);

    if (~isfield(op, 'ephys_aligned_dir') || isempty(op.ephys_aligned_dir)) && ...
            isfield(op, 'paths') && isfield(op.paths, 'fieldtrip')
        op.ephys_aligned_dir = op.paths.fieldtrip;
    end
    assert(isfield(op, 'ephys_aligned_dir') && ~isempty(op.ephys_aligned_dir), ...
        'save_synced_ephys:MissingOutputDir', ...
        'op.ephys_aligned_dir must be specified.');
    op.ephys_aligned_dir = char(op.ephys_aligned_dir);

    if exist(op.ephys_aligned_dir, 'dir') ~= 7
        mkdir(op.ephys_aligned_dir);
    end

    %% 2. Load and validate runs table
    tbl = local_load_runs_table(runs_in);

    required_cols = {'task', 'run', 'ephys_file'};
    missing_cols = setdiff(required_cols, tbl.Properties.VariableNames);
    assert(isempty(missing_cols), 'save_synced_ephys:MissingColumns', ...
        'Runs table is missing required column(s): %s', strjoin(missing_cols, ', '));

    nRows = height(tbl);
    fprintf('save_synced_ephys: found %d row(s) in runs table.\n', nRows);

    % Pre-check non-missing rows for duplicate ephys filenames or duplicate task+run outputs
    active_mask = false(nRows, 1);
    norm_ephys_names = cell(nRows, 1);
    task_run_keys = cell(nRows, 1);
    task_vals = cell(nRows, 1);
    run_vals = cell(nRows, 1);
    ephys_raw_vals = cell(nRows, 1);

    for iRow = 1:nRows
        t_str = local_clean_cell_str(tbl.task(iRow));
        r_str = local_clean_cell_str(tbl.run(iRow));
        e_str = local_clean_cell_str(tbl.ephys_file(iRow));

        task_vals{iRow} = t_str;
        run_vals{iRow} = r_str;
        ephys_raw_vals{iRow} = e_str;

        is_missing_any = isempty(t_str) || isempty(r_str) || isempty(e_str);
        if ~is_missing_any
            active_mask(iRow) = true;
            norm_ephys_names{iRow} = local_normalize_mat_filename(e_str, iRow);
            task_run_keys{iRow} = sprintf('task-%s_run-%s', t_str, r_str);
        end
    end

    if any(active_mask)
        act_ephys = norm_ephys_names(active_mask);
        [u_ephys, ~, ic_e] = unique(act_ephys, 'stable');
        if numel(u_ephys) < numel(act_ephys)
            counts_e = accumarray(ic_e, 1);
            dup_e = u_ephys(counts_e > 1);
            error('save_synced_ephys:DuplicateEphysFile', ...
                'Duplicate ephys_file entries in runs table would overwrite/duplicate outputs: %s', ...
                strjoin(dup_e, ', '));
        end

        act_keys = task_run_keys(active_mask);
        [u_keys, ~, ic_k] = unique(act_keys, 'stable');
        if numel(u_keys) < numel(act_keys)
            counts_k = accumarray(ic_k, 1);
            dup_k = u_keys(counts_k > 1);
            error('save_synced_ephys:DuplicateTaskRun', ...
                'Duplicate (task, run) combinations in runs table would produce identical output filenames: %s', ...
                strjoin(dup_k, ', '));
        end
    end

    % Preallocate summary tracking
    sum_task       = cell(nRows, 1);
    sum_run        = cell(nRows, 1);
    sum_status     = cell(nRows, 1);
    sum_source_mat = cell(nRows, 1);
    sum_output_mat = cell(nRows, 1);

    %% 3. Process each row in runs table
    for iRow = 1:nRows
        t_str = task_vals{iRow};
        r_str = run_vals{iRow};
        e_raw = ephys_raw_vals{iRow};

        sum_task{iRow} = t_str;
        sum_run{iRow}  = r_str;

        if ~active_mask(iRow)
            fprintf('[%d/%d] SKIPPED (missing task, run, or ephys_file).\n', iRow, nRows);
            sum_status{iRow}     = 'skipped_missing_info';
            sum_source_mat{iRow} = '';
            sum_output_mat{iRow} = '';
            continue;
        end

        target_mat_name = norm_ephys_names{iRow};
        op.task = t_str;
        op.run  = r_str;

        % Search ephys_to_align_dir and immediate subdirectories (1 level deep)
        matches = local_find_exact_mat(op.ephys_to_align_dir, target_mat_name);

        if numel(matches) > 1
            op = local_cleanup_iter_fields(op);
            error('save_synced_ephys:MultipleMatches', ...
                'Row %d: multiple matching files found for ''%s'':\n  %s', ...
                iRow, target_mat_name, strjoin(matches, '\n  '));
        elseif isempty(matches)
            op = local_cleanup_iter_fields(op);
            error('save_synced_ephys:FileNotFound', ...
                'Row %d: ephys file ''%s'' not found in ''%s'' or its immediate subdirectories.', ...
                iRow, target_mat_name, op.ephys_to_align_dir);
        end

        src_fpath = matches{1};
        sum_source_mat{iRow} = src_fpath;

        % Check variables inside the .mat file before loading
        varname = op.ephys_to_align_varname;
        file_vars = {whos('-file', src_fpath).name};
        assert(ismember('m_Align', file_vars), 'save_synced_ephys:MissingMAlign', ...
            'Struct ''m_Align'' not found in %s', src_fpath);
        assert(ismember(varname, file_vars), 'save_synced_ephys:MissingEphysVar', ...
            'Variable ''%s'' not found in %s', varname, src_fpath);

        S = load(src_fpath, 'm_Align', varname);

        assert(isstruct(S.m_Align) && ...
            isfield(S.m_Align, 'fcn_translateTime') && ...
            isfield(S.m_Align, 'TimeTrans_PCP_to_CED_byEvent') && ...
            ~isempty(S.m_Align.TimeTrans_PCP_to_CED_byEvent), ...
            'save_synced_ephys:InvalidMAlign', ...
            'm_Align in %s is missing fcn_translateTime or TimeTrans_PCP_to_CED_byEvent.', ...
            src_fpath);

        ephys_struct = S.(varname);
        assert(isstruct(ephys_struct) && isfield(ephys_struct, 'data') && ...
            isstruct(ephys_struct.data), ...
            'save_synced_ephys:MissingDataField', ...
            'Variable ''%s'' in %s does not contain a .data struct.', varname, src_fpath);

        D = ephys_struct.data;
        ft_req = {'trial', 'time', 'fsample', 'label'};
        assert(all(isfield(D, ft_req)) && iscell(D.time) && ~isempty(D.time), ...
            'save_synced_ephys:InvalidFieldTripStruct', ...
            '%s.data in %s is missing required FieldTrip fields (trial, time, fsample, label).', ...
            varname, src_fpath);

        % Translate time vector(s) to master (CED) coordinates
        for iTrl = 1:numel(D.time)
            t_master_aligned = S.m_Align.fcn_translateTime( ...
                D.time{iTrl}, S.m_Align.TimeTrans_PCP_to_CED_byEvent);
            D.time{iTrl} = t_master_aligned;
        end

        % Build BIDS-like output filename and save D and op
        out_fname = sprintf('sub-%s_ses-%s_task-%s_run-%s_ft-ref.mat', ...
            op.sub, op.ses, t_str, r_str);
        out_fpath = fullfile(op.ephys_aligned_dir, out_fname);

        save(out_fpath, 'D', 'op', '-v7.3');

        fprintf('[%d/%d] SAVED: %s  (from %s; t = [%.3f, %.3f] s)\n', ...
            iRow, nRows, out_fname, e_raw, D.time{1}(1), D.time{1}(end));
        sum_status{iRow}     = 'saved';
        sum_output_mat{iRow} = out_fpath;

        op = local_cleanup_iter_fields(op);
    end

    summary_tbl = table(sum_task, sum_run, sum_status, sum_source_mat, sum_output_mat, ...
        'VariableNames', {'task', 'run', 'status', 'source_file', 'saved_file'});
end


% =========================================================================
function tbl = local_load_runs_table(runs_in)
% Load .tsv, .xlsx, or accept a MATLAB table directly while preserving text IDs.
    if istable(runs_in)
        tbl = runs_in;
        return;
    end

    assert((ischar(runs_in) || isstring(runs_in)) && exist(runs_in, 'file') == 2, ...
        'save_synced_ephys:RunsFileNotFound', ...
        'Runs table file not found: %s', char(string(runs_in)));

    [~, ~, ext] = fileparts(char(runs_in));
    switch lower(ext)
        case {'.tsv', '.txt'}
            opts = detectImportOptions(runs_in, 'FileType', 'text', 'Delimiter', '\t');
        case {'.xlsx', '.xls'}
            opts = detectImportOptions(runs_in, 'FileType', 'spreadsheet');
        otherwise
            error('save_synced_ephys:UnsupportedTableFormat', ...
                'Unsupported runs table extension ''%s''. Use .tsv or .xlsx.', ext);
    end

    opts.VariableNamingRule = 'preserve';
    text_cols = intersect(opts.VariableNames, ...
        {'sub', 'ses', 'task', 'step', 'run', 'ephys_file', 'filename', 'suffix', 'filetype', 'filepath'});
    if ~isempty(text_cols)
        opts = setvartype(opts, text_cols, 'string');
    end
    tbl = readtable(runs_in, opts);
end


% =========================================================================
function s = local_clean_cell_str(val)
% Convert a table entry to a trimmed char string; return '' if empty/missing/NaN.
    if iscell(val)
        val = val{1};
    end
    if isempty(val) || (isnumeric(val) && isscalar(val) && isnan(val)) || ...
            (islogical(val) && isscalar(val) && ~val)
        s = '';
        return;
    end
    str_val = string(val);
    if isscalar(str_val) && ismissing(str_val)
        s = '';
        return;
    end
    s = strtrim(char(str_val));
    if isempty(s) || strcmpi(s, 'nan') || strcmpi(s, '<missing>') || strcmpi(s, 'na')
        s = '';
    end
end


% =========================================================================
function mat_name = local_normalize_mat_filename(raw_name, row_idx)
% Validate ephys_file entry and ensure it ends with '.mat'. Reject paths or
% non-.mat extensions explicitly.
    [p, stem, ext] = fileparts(raw_name);
    assert(isempty(p), 'save_synced_ephys:InvalidEphysFilePath', ...
        'Row %d: ephys_file ''%s'' must be a filename, not a path.', row_idx, raw_name);
    assert(~isempty(stem), 'save_synced_ephys:InvalidEphysFileName', ...
        'Row %d: ephys_file ''%s'' has an empty filename stem.', row_idx, raw_name);

    if isempty(ext)
        mat_name = [stem, '.mat'];
    else
        assert(strcmpi(ext, '.mat'), 'save_synced_ephys:InvalidEphysExtension', ...
            'Row %d: ephys_file ''%s'' must have extension ''.mat'' (found ''%s'').', ...
            row_idx, raw_name, ext);
        mat_name = [stem, '.mat'];
    end
end


% =========================================================================
function matches = local_find_exact_mat(root_dir, target_mat_name)
% Search root_dir and immediate subdirectories (1 level deep) for exact target_mat_name.
    search_dirs = {root_dir};
    entries = dir(root_dir);
    for iE = 1:numel(entries)
        if entries(iE).isdir && ~ismember(entries(iE).name, {'.', '..'})
            search_dirs{end+1} = fullfile(root_dir, entries(iE).name); %#ok<AGROW>
        end
    end

    matches = {};
    for iD = 1:numel(search_dirs)
        cand_path = fullfile(search_dirs{iD}, target_mat_name);
        if exist(cand_path, 'file') == 2
            d = dir(cand_path);
            if ~isempty(d) && ~d(1).isdir && strcmp(d(1).name, target_mat_name)
                matches{end+1} = cand_path; %#ok<AGROW>
            end
        end
    end
    matches = unique(matches, 'stable');
end


% =========================================================================
function op = local_cleanup_iter_fields(op)
    if isfield(op, 'task')
        op = rmfield(op, 'task');
    end
    if isfield(op, 'run')
        op = rmfield(op, 'run');
    end
end
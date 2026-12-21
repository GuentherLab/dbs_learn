%% Top-level script for saving GTC-aligned FieldTrip ephys files & updating runs table
clear;
clc;

op.sub = 'sap022';
op.ses = 'stut';
paths = setpaths_dbs_learn(op);

op.ephys_to_align_dir       = paths.src_dbs;
op.master_file_dir          = paths.src_ced;
op.ephys_aligned_dir        = paths.fieldtrip;
op.ephys_to_align_varname   = 'PCP';
op.sync                     = paths.sync_ses;
op.strict_sync_check        = true;
op.save_updated_runs_table  = 0;
op.paths                    = paths; % saved into the new FieldTrip file

runs_in = paths.runs;

[sync_summary, op_out, runs_out] = do_ephys_syncing(runs_in, op);


function [summary_tbl, op, runs_out] = do_ephys_syncing(runs_in, op)
% DO_EPHYS_SYNCING  Align FieldTrip ephys files to master clock in GTC,
%   reconcile master GTC bounds against op.sync (via mat_file), propagate
%   shared ephys times, compute baseline GTC windows, and update runs table.

    %% 1. Parse and validate options
    if nargin < 2 || isempty(op)
        op = struct();
    end

    assert(isfield(op, 'sub') && ~isempty(op.sub), 'do_ephys_syncing:MissingSub', ...
        'op.sub must be specified.');
    assert(isfield(op, 'ses') && ~isempty(op.ses), 'do_ephys_syncing:MissingSes', ...
        'op.ses must be specified.');
    op.sub = char(op.sub);
    op.ses = char(op.ses);

    op = local_apply_op_defaults(op, runs_in);

    if exist(op.ephys_aligned_dir, 'dir') ~= 7
        mkdir(op.ephys_aligned_dir);
    end

    %% 2. Load and validate runs table
    [tbl, runs_source_file] = local_load_table(runs_in, 'runs');

    required_cols = {'task', 'run', 'ephys_file'};
    missing_cols = setdiff(required_cols, tbl.Properties.VariableNames);
    assert(isempty(missing_cols), 'do_ephys_syncing:MissingColumns', ...
        'Runs table is missing required column(s): %s', strjoin(missing_cols, ', '));

    has_master_col = ismember('master_file', tbl.Properties.VariableNames);
    has_ced_col    = ismember('ced_file', tbl.Properties.VariableNames);
    assert(has_master_col || has_ced_col, 'do_ephys_syncing:MissingMasterCol', ...
        'Runs table must contain ''master_file'' (or legacy ''ced_file'').');

    nRows = height(tbl);
    fprintf('do_ephys_syncing: found %d row(s) in runs table.\n', nRows);

    task_vals   = cell(nRows, 1);
    run_vals    = cell(nRows, 1);
    step_vals   = cell(nRows, 1);
    ephys_raw   = cell(nRows, 1);
    master_raw  = cell(nRows, 1);
    shared_task = cell(nRows, 1);
    shared_run  = cell(nRows, 1);
    active_mask = false(nRows, 1);
    norm_ephys  = cell(nRows, 1);
    tr_keys     = cell(nRows, 1);

    has_step_col        = ismember('step', tbl.Properties.VariableNames);
    has_shared_task_col = ismember('ephys_shared_task', tbl.Properties.VariableNames);
    has_shared_run_col  = ismember('ephys_shared_run', tbl.Properties.VariableNames);

    for iRow = 1:nRows
        task_vals{iRow}   = local_clean_cell_str(tbl.task(iRow));
        run_vals{iRow}    = local_clean_cell_str(tbl.run(iRow));
        step_vals{iRow}   = local_get_optional_str(tbl, has_step_col, 'step', iRow);
        ephys_raw{iRow}   = local_clean_cell_str(tbl.ephys_file(iRow));
        shared_task{iRow} = local_get_optional_str(tbl, has_shared_task_col, 'ephys_shared_task', iRow);
        shared_run{iRow}  = local_get_optional_str(tbl, has_shared_run_col, 'ephys_shared_run', iRow);

        m_str = '';
        if has_master_col
            m_str = local_clean_cell_str(tbl.master_file(iRow));
        end
        if isempty(m_str) && has_ced_col
            m_str = local_clean_cell_str(tbl.ced_file(iRow));
        end
        master_raw{iRow} = m_str;

        if ~isempty(task_vals{iRow}) && ~isempty(run_vals{iRow})
            tr_keys{iRow} = local_make_tr_key(task_vals{iRow}, run_vals{iRow});
        end

        if ~isempty(task_vals{iRow}) && ~isempty(run_vals{iRow}) && ~isempty(ephys_raw{iRow})
            active_mask(iRow) = true;
            norm_ephys{iRow}  = local_normalize_mat_filename(ephys_raw{iRow}, iRow);
        end
    end

    local_validate_unique_active(active_mask, norm_ephys, tr_keys);

    % Load optional audio sync table for master GTC cross-checking (via mat_file)
    sync_masters = local_load_sync_masters(op.sync, op);

    %% 3. Pass 1: Process direct ephys rows, resolve master GTC times, reconcile with op.sync
    sum_task       = task_vals;
    sum_run        = run_vals;
    sum_status     = repmat({''}, nRows, 1);
    sum_source_mat = repmat({''}, nRows, 1);
    sum_output_mat = repmat({''}, nRows, 1);

    starts_master   = nan(nRows, 1);
    ends_master     = nan(nRows, 1);
    duration_master = nan(nRows, 1);
    ephys_starts    = nan(nRows, 1);
    ephys_ends      = nan(nRows, 1);
    ephys_duration  = nan(nRows, 1);

    gtc_cache = containers.Map('KeyType', 'char', 'ValueType', 'any');

    for iRow = 1:nRows
        t_str = task_vals{iRow};
        r_str = run_vals{iRow};
        m_raw = master_raw{iRow};

        % Resolve master GTC metadata if master_file is provided
        if ~isempty(m_raw)
            if isKey(gtc_cache, m_raw)
                m_info = gtc_cache(m_raw);
            else
                m_info = local_resolve_master_gtc(m_raw, op);
                gtc_cache(m_raw) = m_info;
            end
            starts_master(iRow)   = m_info.start_sec;
            ends_master(iRow)     = m_info.end_sec;
            duration_master(iRow) = m_info.duration_sec;

            if ~isempty(sync_masters)
                local_reconcile_master_gtc(iRow, t_str, r_str, m_raw, m_info, sync_masters, op);
            end
        end

        if ~active_mask(iRow)
            if ~isempty(shared_task{iRow}) && ~isempty(shared_run{iRow})
                sum_status{iRow} = 'pending_shared_ephys';
            else
                fprintf('[%d/%d] SKIPPED (missing task, run, or ephys_file).\n', iRow, nRows);
                sum_status{iRow} = 'skipped_missing_info';
            end
            continue;
        end

        target_mat_name = norm_ephys{iRow};
        op.task = t_str;
        op.run  = r_str;

        matches = local_find_exact_mat(op.ephys_to_align_dir, target_mat_name);
        if numel(matches) > 1
            op = local_cleanup_iter_fields(op);
            error('do_ephys_syncing:MultipleMatches', ...
                'Row %d: multiple matching files found for ''%s'':\n  %s', ...
                iRow, target_mat_name, strjoin(matches, '\n  '));
        elseif isempty(matches)
            op = local_cleanup_iter_fields(op);
            error('do_ephys_syncing:FileNotFound', ...
                'Row %d: ephys file ''%s'' not found in ''%s'' or its immediate subdirectories.', ...
                iRow, target_mat_name, op.ephys_to_align_dir);
        end

        src_fpath = matches{1};
        sum_source_mat{iRow} = src_fpath;

        varname = op.ephys_to_align_varname;
        file_vars = {whos('-file', src_fpath).name};
        assert(ismember('m_Align', file_vars), 'do_ephys_syncing:MissingMAlign', ...
            'Struct ''m_Align'' not found in %s', src_fpath);
        assert(ismember(varname, file_vars), 'do_ephys_syncing:MissingEphysVar', ...
            'Variable ''%s'' not found in %s', varname, src_fpath);

        S = load(src_fpath, 'm_Align', varname);
        assert(isstruct(S.m_Align) && isfield(S.m_Align, 'fcn_translateTime') && ...
            isfield(S.m_Align, 'TimeTrans_PCP_to_CED_byEvent') && ...
            ~isempty(S.m_Align.TimeTrans_PCP_to_CED_byEvent), ...
            'do_ephys_syncing:InvalidMAlign', ...
            'm_Align in %s is missing fcn_translateTime or TimeTrans_PCP_to_CED_byEvent.', src_fpath);

        ephys_struct = S.(varname);
        assert(isstruct(ephys_struct) && isfield(ephys_struct, 'data') && isstruct(ephys_struct.data), ...
            'do_ephys_syncing:MissingDataField', ...
            'Variable ''%s'' in %s does not contain a .data struct.', varname, src_fpath);

        D = ephys_struct.data;
        ft_req = {'trial', 'time', 'fsample', 'label'};
        assert(all(isfield(D, ft_req)) && iscell(D.time) && ~isempty(D.time), ...
            'do_ephys_syncing:InvalidFieldTripStruct', ...
            '%s.data in %s is missing required FieldTrip fields.', varname, src_fpath);

        assert(isfinite(starts_master(iRow)), 'do_ephys_syncing:MissingMasterGTC', ...
            'Row %d (task=%s, run=%s): could not resolve master GTC start time.', iRow, t_str, r_str);

        mas_gtc_start = starts_master(iRow);
        t_min = Inf;
        t_max = -Inf;

        for iTrl = 1:numel(D.time)
            t_ced = S.m_Align.fcn_translateTime(D.time{iTrl}, S.m_Align.TimeTrans_PCP_to_CED_byEvent);
            t_gtc = mas_gtc_start + t_ced;
            D.time{iTrl} = t_gtc;
            t_min = min(t_min, min(t_gtc));
            t_max = max(t_max, max(t_gtc));
        end

        ephys_starts(iRow)   = t_min;
        ephys_ends(iRow)     = t_max;
        ephys_duration(iRow) = t_max - t_min;

        op.time_coords       = 'gtc';
        op.mas_gtc_start_sec = mas_gtc_start;

        out_fname = sprintf('sub-%s_ses-%s_task-%s_run-%s_ft-ref.mat', op.sub, op.ses, t_str, r_str);
        out_fpath = fullfile(op.ephys_aligned_dir, out_fname);
        save(out_fpath, 'D', 'op', '-v7.3');

        fprintf('[%d/%d] SAVED: %s  (GTC t = [%.3f, %.3f] s)\n', ...
            iRow, nRows, out_fname, t_min, t_max);
        sum_status{iRow}     = 'saved';
        sum_output_mat{iRow} = out_fpath;

        op = local_cleanup_iter_fields(op);
    end

    %% 4. Propagate ephys GTC times to ephys_shared_* rows
    key_to_row = containers.Map('KeyType', 'char', 'ValueType', 'double');
    for iRow = 1:nRows
        if ~isempty(tr_keys{iRow}) && isfinite(ephys_starts(iRow))
            key_to_row(tr_keys{iRow}) = iRow;
        end
    end

    for iRow = 1:nRows
        if ~isempty(shared_task{iRow}) && ~isempty(shared_run{iRow})
            src_key = local_make_tr_key(shared_task{iRow}, shared_run{iRow});
            if isKey(key_to_row, src_key)
                src_row = key_to_row(src_key);
                if ~isfinite(ephys_starts(iRow))
                    ephys_starts(iRow)   = ephys_starts(src_row);
                    ephys_ends(iRow)     = ephys_ends(src_row);
                    ephys_duration(iRow) = ephys_duration(src_row);
                end
                if ~isfinite(starts_master(iRow))
                    starts_master(iRow)   = starts_master(src_row);
                    ends_master(iRow)     = ends_master(src_row);
                    duration_master(iRow) = duration_master(src_row);
                end
                if strcmp(sum_status{iRow}, 'pending_shared_ephys')
                    sum_status{iRow}     = 'shared_from_source';
                    sum_output_mat{iRow} = sum_output_mat{src_row};
                end
            else
                msg = sprintf('Row %d references shared ephys (%s, %s) which was not synced.', ...
                    iRow, shared_task{iRow}, shared_run{iRow});
                local_report_check(msg, op.strict_sync_check, 'do_ephys_syncing:MissingSharedSource');
                if strcmp(sum_status{iRow}, 'pending_shared_ephys')
                    sum_status{iRow} = 'skipped_missing_shared_source';
                end
            end
        end
    end

    %% 5. Pass 2: Compute baseline GTC windows from baseline row's master start
    [base_starts, base_ends, base_duration] = local_compute_baseline_gtc( ...
        tbl, task_vals, run_vals, step_vals, starts_master, ends_master, op);

    %% 6. Assemble updated runs table, trash-backup old file if saving, write .xlsx
    runs_out = local_insert_gtc_columns(tbl, ...
        starts_master, ends_master, duration_master, ...
        base_starts, base_ends, base_duration, ...
        ephys_starts, ephys_ends, ephys_duration);

    if op.save_updated_runs_table && ~isempty(op.runs_table_savename)
        local_save_runs_with_trash_backup(runs_out, op.runs_table_savename, runs_source_file);
    end

    summary_tbl = table(sum_task, sum_run, sum_status, sum_source_mat, sum_output_mat, ...
        'VariableNames', {'task', 'run', 'status', 'source_file', 'saved_file'});
end


% =========================================================================
function op = local_apply_op_defaults(op, runs_in)
    if ~isfield(op, 'ephys_to_align_varname') || isempty(op.ephys_to_align_varname)
        op.ephys_to_align_varname = 'PCP';
    end
    op.ephys_to_align_varname = char(op.ephys_to_align_varname);

    if (~isfield(op, 'ephys_to_align_dir') || isempty(op.ephys_to_align_dir)) && ...
            isfield(op, 'paths') && isfield(op.paths, 'src_dbs')
        op.ephys_to_align_dir = op.paths.src_dbs;
    end
    assert(isfield(op, 'ephys_to_align_dir') && exist(op.ephys_to_align_dir, 'dir') == 7, ...
        'do_ephys_syncing:MissingInputDir', 'op.ephys_to_align_dir does not exist.');
    op.ephys_to_align_dir = char(op.ephys_to_align_dir);

    if (~isfield(op, 'master_file_dir') || isempty(op.master_file_dir)) && ...
            isfield(op, 'paths') && isstruct(op.paths)
        if isfield(op.paths, 'src_ced') && ~isempty(op.paths.src_ced)
            op.master_file_dir = op.paths.src_ced;
        elseif isfield(op.paths, 'ced') && ~isempty(op.paths.ced)
            op.master_file_dir = op.paths.ced;
        end
    end
    if ~isfield(op, 'master_file_dir') || isempty(op.master_file_dir)
        op.master_file_dir = op.ephys_to_align_dir;
    end
    op.master_file_dir = char(op.master_file_dir);

    if (~isfield(op, 'ephys_aligned_dir') || isempty(op.ephys_aligned_dir)) && ...
            isfield(op, 'paths') && isfield(op.paths, 'fieldtrip')
        op.ephys_aligned_dir = op.paths.fieldtrip;
    end
    assert(isfield(op, 'ephys_aligned_dir') && ~isempty(op.ephys_aligned_dir), ...
        'do_ephys_syncing:MissingOutputDir', 'op.ephys_aligned_dir must be specified.');
    op.ephys_aligned_dir = char(op.ephys_aligned_dir);

    if ~isfield(op, 'sync'), op.sync = ''; end
    if ~isfield(op, 'master_data_suffix') || isempty(op.master_data_suffix), op.master_data_suffix = 'CED_init'; end
    if ~isfield(op, 'master_data_varname') || isempty(op.master_data_varname), op.master_data_varname = 'preprocCED'; end
    if ~isfield(op, 'master_data_fieldname') || isempty(op.master_data_fieldname), op.master_data_fieldname = 'fileStartTime_dt'; end
    if ~isfield(op, 'gtc_match_tol_sec') || isempty(op.gtc_match_tol_sec), op.gtc_match_tol_sec = 0.05; end
    if ~isfield(op, 'strict_sync_check') || isempty(op.strict_sync_check), op.strict_sync_check = true; end
    if ~isfield(op, 'save_updated_runs_table') || isempty(op.save_updated_runs_table), op.save_updated_runs_table = true; end

    if ~isfield(op, 'runs_table_savename') || isempty(op.runs_table_savename)
        if ischar(runs_in) || isstring(runs_in)
            [p, n, ~] = fileparts(char(runs_in));
            op.runs_table_savename = fullfile(p, [n, '_gtc.xlsx']);
        else
            op.runs_table_savename = fullfile(op.ephys_aligned_dir, ...
                sprintf('sub-%s_ses-%s_runs_gtc.xlsx', op.sub, op.ses));
        end
    else
        [p, n, ~] = fileparts(char(op.runs_table_savename));
        op.runs_table_savename = fullfile(p, [n, '.xlsx']);
    end
end


% =========================================================================
function m_info = local_resolve_master_gtc(master_raw, op)
    m_info = struct('mat_path', '', 'start_sec', NaN, 'end_sec', NaN, 'duration_sec', NaN);

    search_dirs = {op.master_file_dir};
    if isfield(op, 'paths') && isstruct(op.paths)
        for fn = {'src_ced', 'ced', 'src_dbs'}
            f = fn{1};
            if isfield(op.paths, f) && isfolder(op.paths.(f))
                search_dirs{end+1} = op.paths.(f); %#ok<AGROW>
            end
        end
    end
    search_dirs{end+1} = op.ephys_to_align_dir;
    search_dirs = unique(search_dirs, 'stable');

    cand_paths = {};
    if exist(master_raw, 'file') == 2
        cand_paths{end+1} = master_raw; %#ok<AGROW>
    end

    [~, stem, ext] = fileparts(master_raw);
    if strcmpi(ext, '.mat')
        mat_name = [stem, '.mat'];
    else
        mat_name = '';
    end

    if ~isempty(mat_name)
        for d = 1:numel(search_dirs)
            if isfolder(search_dirs{d})
                cand_paths = [cand_paths, local_find_exact_mat(search_dirs{d}, mat_name)]; %#ok<AGROW>
            end
        end
    end

    % Fallback: match <stem_up_to_suffix>*.mat (1 level deep inside each search_dir)
    if isempty(cand_paths)
        suffix_clean = regexprep(char(op.master_data_suffix), '^_+', '');
        idx = strfind(stem, suffix_clean);
        if ~isempty(idx)
            prefix = stem(1:(idx(end) + numel(suffix_clean) - 1));
        else
            prefix = stem;
        end
        for d = 1:numel(search_dirs)
            if ~isfolder(search_dirs{d}), continue; end
            dirs_to_check = {search_dirs{d}};
            entries = dir(search_dirs{d});
            for iE = 1:numel(entries)
                if entries(iE).isdir && ~ismember(entries(iE).name, {'.', '..'})
                    dirs_to_check{end+1} = fullfile(search_dirs{d}, entries(iE).name); %#ok<AGROW>
                end
            end
            for iD = 1:numel(dirs_to_check)
                listing = dir(fullfile(dirs_to_check{iD}, [prefix, '*.mat']));
                for k = 1:numel(listing)
                    if ~listing(k).isdir
                        cand_paths{end+1} = fullfile(dirs_to_check{iD}, listing(k).name); %#ok<AGROW>
                    end
                end
            end
        end
    end

    cand_paths = unique(cand_paths, 'stable');
    assert(~isempty(cand_paths), 'do_ephys_syncing:MasterMetaNotFound', ...
        'Could not locate master metadata .mat for ''%s'' in op.master_file_dir (%s).', ...
        master_raw, op.master_file_dir);
    assert(numel(cand_paths) == 1, 'do_ephys_syncing:AmbiguousMasterMeta', ...
        'Multiple master metadata files matched ''%s'':\n  %s', master_raw, strjoin(cand_paths, '\n  '));

    mat_path = cand_paths{1};
    m_info.mat_path = mat_path;

    S = load(mat_path, op.master_data_varname);
    assert(isfield(S, op.master_data_varname), 'do_ephys_syncing:MissingMasterVar', ...
        'Variable ''%s'' not found in %s.', op.master_data_varname, mat_path);
    ms = S.(op.master_data_varname);
    assert(isstruct(ms) && isfield(ms, op.master_data_fieldname), 'do_ephys_syncing:MissingMasterField', ...
        'Field ''%s'' not found in %s (%s).', op.master_data_fieldname, op.master_data_varname, mat_path);

    start_sec = local_datetime_to_sec_since_midnight(ms.(op.master_data_fieldname), mat_path);
    m_info.start_sec = start_sec;

    dur_sec = NaN;
    for dur_field = {'duration_sec', 'fileDuration_sec', 'totalDuration_sec', 'duration'}
        df = dur_field{1};
        if isfield(ms, df) && isnumeric(ms.(df)) && isscalar(ms.(df)) && isfinite(ms.(df))
            dur_sec = double(ms.(df));
            break;
        end
    end
    m_info.duration_sec = dur_sec;
    if isfinite(dur_sec)
        m_info.end_sec = start_sec + dur_sec;
    end
end


% =========================================================================
function sync_masters = local_load_sync_masters(sync_in, op)
    sync_masters = [];
    if isempty(sync_in) || (isstring(sync_in) && all(ismissing(sync_in)))
        return;
    end
    [tbl, ~] = local_load_table(sync_in, 'sync');
    if ~ismember('master', tbl.Properties.VariableNames)
        warning('do_ephys_syncing:SyncMissingMasterCol', 'op.sync has no ''master'' column; skipping check.');
        return;
    end
    if ~ismember('mat_file', tbl.Properties.VariableNames)
        msg = 'op.sync is missing required ''mat_file'' column for master GTC reconciliation.';
        local_report_check(msg, op.strict_sync_check, 'do_ephys_syncing:SyncMissingMatFileCol');
        return;
    end
    is_m = local_to_logical_master(tbl.master);
    sync_masters = tbl(is_m, :);
end


% =========================================================================
function local_reconcile_master_gtc(iRow, t_str, r_str, m_raw, m_info, sync_masters, op)
    if ~ismember('mat_file', sync_masters.Properties.VariableNames)
        msg = sprintf('Row %d (task=%s, run=%s): op.sync master rows lack ''mat_file'' column.', ...
            iRow, t_str, r_str);
        local_report_check(msg, op.strict_sync_check, 'do_ephys_syncing:SyncMissingMatFileCol');
        return;
    end

    target_mat = local_normalize_mat_ref(m_raw);
    match_idx = [];
    for k = 1:height(sync_masters)
        cand_raw = local_clean_cell_str(sync_masters.mat_file(k));
        if isempty(cand_raw)
            continue;
        end
        if strcmpi(local_normalize_mat_ref(cand_raw), target_mat)
            match_idx(end+1) = k; %#ok<AGROW>
        end
    end

    if isempty(match_idx)
        msg = sprintf('Row %d (task=%s, run=%s): mat_file ''%s'' not found in op.sync master rows.', ...
            iRow, t_str, r_str, target_mat);
        local_report_check(msg, op.strict_sync_check, 'do_ephys_syncing:SyncMasterNotFound');
        return;
    end

    k = match_idx(1);
    if all(ismember({'starts', 'ends', 'duration'}, sync_masters.Properties.VariableNames))
        s_sync = local_to_double_scalar(sync_masters.starts(k));
        e_sync = local_to_double_scalar(sync_masters.ends(k));
        d_sync = local_to_double_scalar(sync_masters.duration(k));

        if isfinite(s_sync) && isfinite(m_info.start_sec)
            diff_s = abs(s_sync - m_info.start_sec);
            if abs(diff_s - 86400) < op.gtc_match_tol_sec
                msg = sprintf('Row %d: master start differs by 86400 s (midnight rollover) vs op.sync.', iRow);
                local_report_check(msg, op.strict_sync_check, 'do_ephys_syncing:MidnightRolloverMismatch');
            elseif diff_s > op.gtc_match_tol_sec
                msg = sprintf('Row %d: master start GTC mismatch (ephys=%.3f, sync=%.3f, diff=%.3f s).', ...
                    iRow, m_info.start_sec, s_sync, diff_s);
                local_report_check(msg, op.strict_sync_check, 'do_ephys_syncing:MasterStartMismatch');
            end
        end

        if isfinite(e_sync) && isfinite(m_info.end_sec)
            diff_e = abs(e_sync - m_info.end_sec);
            if diff_e > op.gtc_match_tol_sec
                msg = sprintf('Row %d: master end GTC mismatch (ephys=%.3f, sync=%.3f, diff=%.3f s).', ...
                    iRow, m_info.end_sec, e_sync, diff_e);
                local_report_check(msg, op.strict_sync_check, 'do_ephys_syncing:MasterEndMismatch');
            end
        end

        if isfinite(d_sync) && isfinite(m_info.duration_sec)
            diff_d = abs(d_sync - m_info.duration_sec);
            if diff_d > op.gtc_match_tol_sec
                msg = sprintf('Row %d: master duration mismatch (ephys=%.3f, sync=%.3f, diff=%.3f s).', ...
                    iRow, m_info.duration_sec, d_sync, diff_d);
                local_report_check(msg, op.strict_sync_check, 'do_ephys_syncing:MasterDurationMismatch');
            end
        end
    end
end


% =========================================================================
function [base_starts, base_ends, base_duration] = local_compute_baseline_gtc( ...
        tbl, task_vals, run_vals, step_vals, starts_master, ends_master, op)
    nRows = height(tbl);
    base_starts   = nan(nRows, 1);
    base_ends     = nan(nRows, 1);
    base_duration = nan(nRows, 1);

    has_bt = ismember('base_task', tbl.Properties.VariableNames);
    has_br = ismember('base_run', tbl.Properties.VariableNames);
    has_bs = ismember('base_step', tbl.Properties.VariableNames);
    has_b0 = ismember('base_starts_master_relative', tbl.Properties.VariableNames);
    has_b1 = ismember('base_ends_master_relative', tbl.Properties.VariableNames);
    if ~(has_bt && has_br && has_b0 && has_b1)
        return;
    end

    for iRow = 1:nRows
        b0 = local_to_double_scalar(tbl.base_starts_master_relative(iRow));
        b1 = local_to_double_scalar(tbl.base_ends_master_relative(iRow));
        if ~isfinite(b0) || ~isfinite(b1)
            continue;
        end

        bt = local_clean_cell_str(tbl.base_task(iRow));
        br = local_clean_cell_str(tbl.base_run(iRow));
        bs = local_get_optional_str(tbl, has_bs, 'base_step', iRow);

        match_rows = find(strcmpi(task_vals, bt) & strcmpi(run_vals, br));
        if ~isempty(bs) && numel(match_rows) > 1
            step_match = match_rows(strcmpi(step_vals(match_rows), bs));
            if ~isempty(step_match), match_rows = step_match; end
        end

        if isempty(match_rows)
            msg = sprintf('Row %d: baseline reference (task=%s, run=%s, step=%s) not found.', ...
                iRow, bt, br, bs);
            local_report_check(msg, op.strict_sync_check, 'do_ephys_syncing:MissingBaselineRow');
            continue;
        end

        b_row = match_rows(1);
        b_mas_start = starts_master(b_row);
        if ~isfinite(b_mas_start)
            msg = sprintf('Row %d: baseline row %d has no finite starts_master.', iRow, b_row);
            local_report_check(msg, op.strict_sync_check, 'do_ephys_syncing:MissingBaselineMasterGTC');
            continue;
        end

        base_starts(iRow)   = b_mas_start + b0;
        base_ends(iRow)     = b_mas_start + b1;
        base_duration(iRow) = base_ends(iRow) - base_starts(iRow);

        if isfinite(ends_master(b_row)) && ...
                (base_starts(iRow) < b_mas_start || base_ends(iRow) > ends_master(b_row))
            msg = sprintf('Row %d: baseline GTC [%.3f, %.3f] outside baseline master [%.3f, %.3f].', ...
                iRow, base_starts(iRow), base_ends(iRow), b_mas_start, ends_master(b_row));
            local_report_check(msg, op.strict_sync_check, 'do_ephys_syncing:BaselineOutOfBounds');
        end
    end
end


% =========================================================================
function runs_out = local_insert_gtc_columns(tbl, ...
        starts_master, ends_master, duration_master, ...
        base_starts, base_ends, base_duration, ...
        ephys_starts, ephys_ends, ephys_duration)
    new_names = {'starts_master', 'ends_master', 'duration_master', ...
                 'base_starts', 'base_ends', 'base_duration', ...
                 'ephys_starts', 'ephys_ends', 'ephys_duration'};
    drop = intersect(tbl.Properties.VariableNames, new_names, 'stable');
    base_tbl = tbl;
    if ~isempty(drop)
        base_tbl(:, drop) = [];
    end

    gtc_tbl = table(starts_master, ends_master, duration_master, ...
        base_starts, base_ends, base_duration, ...
        ephys_starts, ephys_ends, ephys_duration, ...
        'VariableNames', new_names);

    runs_out = [base_tbl, gtc_tbl];
end


% =========================================================================
function local_save_runs_with_trash_backup(runs_out, out_path, src_path)
    out_dir = fileparts(out_path);
    if ~isempty(out_dir) && ~isfolder(out_dir)
        mkdir(out_dir);
    end

    target_to_cycle = '';
    if exist(out_path, 'file') == 2
        target_to_cycle = out_path;
    elseif ~isempty(src_path) && exist(src_path, 'file') == 2 && ~strcmpi(out_path, src_path)
        target_to_cycle = src_path;
    end

    if ~isempty(target_to_cycle)
        [p, n, ext] = fileparts(target_to_cycle);
        tmp_copy = fullfile(p, sprintf('%s_prev_backup_%s%s', n, datestr(now, 'yyyymmdd_HHMMSS'), ext));
        copyfile(target_to_cycle, tmp_copy);
        prev_rec = recycle('on');
        try
            delete(tmp_copy);
        catch ME
            warning('do_ephys_syncing:TrashBackupFailed', ...
                'Could not recycle backup copy %s (%s).', tmp_copy, ME.message);
        end
        recycle(prev_rec);
    end

    writetable(runs_out, out_path);
end


% =========================================================================
function local_report_check(msg, is_strict, err_id)
    if is_strict
        error(err_id, '%s', msg);
    else
        warning(err_id, '%s', msg);
    end
end


% =========================================================================
function [tbl, source_file] = local_load_table(src_in, kind)
    if istable(src_in)
        tbl = src_in;
        source_file = '';
        return;
    end
    source_file = char(string(src_in));
    assert(exist(source_file, 'file') == 2, 'do_ephys_syncing:FileNotFound', ...
        '%s table not found: %s', kind, source_file);
    [~, ~, ext] = fileparts(source_file);
    if strcmpi(ext, '.tsv') || strcmpi(ext, '.txt')
        opts = detectImportOptions(source_file, 'FileType', 'text', 'Delimiter', '\t');
    else
        opts = detectImportOptions(source_file, 'FileType', 'spreadsheet');
    end
    opts.VariableNamingRule = 'preserve';
    tbl = readtable(source_file, opts);
end


% =========================================================================
function sec_midnight = local_datetime_to_sec_since_midnight(raw_dt, context_path)
    if isdatetime(raw_dt)
        assert(isscalar(raw_dt) && ~isnat(raw_dt), 'do_ephys_syncing:InvalidTimestamp', ...
            'Invalid datetime in %s', context_path);
        sec_midnight = seconds(timeofday(raw_dt));
    elseif ischar(raw_dt) || isstring(raw_dt)
        dt_obj = datetime(strtrim(char(raw_dt)));
        assert(~isnat(dt_obj), 'do_ephys_syncing:InvalidTimestamp', ...
            'Could not parse timestamp ''%s'' in %s', char(raw_dt), context_path);
        sec_midnight = seconds(timeofday(dt_obj));
    elseif isnumeric(raw_dt) && isscalar(raw_dt) && isfinite(raw_dt)
        if raw_dt > 1e5
            sec_midnight = seconds(timeofday(datetime(raw_dt, 'ConvertFrom', 'datenum')));
        else
            sec_midnight = double(raw_dt);
        end
    else
        error('do_ephys_syncing:UnsupportedTimestampType', ...
            'Unsupported timestamp type (%s) in %s', class(raw_dt), context_path);
    end
end


% =========================================================================
function local_validate_unique_active(active_mask, norm_ephys, tr_keys)
    if ~any(active_mask), return; end
    act_e = norm_ephys(active_mask);
    [u_e, ~, ic_e] = unique(act_e, 'stable');
    if numel(u_e) < numel(act_e)
        c = accumarray(ic_e, 1);
        error('do_ephys_syncing:DuplicateEphysFile', ...
            'Duplicate ephys_file entries: %s', strjoin(u_e(c > 1), ', '));
    end
    act_k = tr_keys(active_mask);
    [u_k, ~, ic_k] = unique(act_k, 'stable');
    if numel(u_k) < numel(act_k)
        c = accumarray(ic_k, 1);
        error('do_ephys_syncing:DuplicateTaskRun', ...
            'Duplicate (task, run) entries: %s', strjoin(u_k(c > 1), ', '));
    end
end


% =========================================================================
function k = local_make_tr_key(t_str, r_str)
    k = sprintf('task-%s_run-%s', lower(strtrim(t_str)), lower(strtrim(r_str)));
end


% =========================================================================
function norm_name = local_normalize_mat_ref(raw_ref)
    [~, stem, ext] = fileparts(strtrim(char(raw_ref)));
    if isempty(ext)
        norm_name = [stem, '.mat'];
    else
        norm_name = [stem, ext];
    end
end


% =========================================================================
function s = local_get_optional_str(tbl, has_col, col_name, iRow)
    if has_col
        s = local_clean_cell_str(tbl.(col_name)(iRow));
    else
        s = '';
    end
end


% =========================================================================
function s = local_clean_cell_str(val)
    if iscell(val), val = val{1}; end
    if isempty(val) || (isnumeric(val) && isscalar(val) && isnan(val))
        s = ''; return;
    end
    sv = string(val);
    if isscalar(sv) && ismissing(sv), s = ''; return; end
    s = strtrim(char(sv));
    if isempty(s) || any(strcmpi(s, {'nan', '<missing>', 'na'}))
        s = '';
    end
end


% =========================================================================
function v = local_to_double_scalar(val)
    if iscell(val), val = val{1}; end
    if isnumeric(val) || islogical(val)
        v = double(val);
    else
        v = str2double(string(val));
    end
    if ~isscalar(v), v = v(1); end
end


% =========================================================================
function is_m = local_to_logical_master(master_col)
    if islogical(master_col)
        is_m = master_col;
    elseif isnumeric(master_col)
        is_m = (master_col == 1);
    else
        s = strtrim(string(master_col));
        is_m = (s == "1") | strcmpi(s, "true");
    end
end


% =========================================================================
function mat_name = local_normalize_mat_filename(raw_name, row_idx)
    [p, stem, ext] = fileparts(raw_name);
    assert(isempty(p), 'do_ephys_syncing:InvalidEphysFilePath', ...
        'Row %d: ephys_file ''%s'' must be a filename, not a path.', row_idx, raw_name);
    assert(~isempty(stem), 'do_ephys_syncing:InvalidEphysFileName', ...
        'Row %d: ephys_file ''%s'' has an empty stem.', row_idx, raw_name);
    if isempty(ext)
        mat_name = [stem, '.mat'];
    else
        assert(strcmpi(ext, '.mat'), 'do_ephys_syncing:InvalidEphysExtension', ...
            'Row %d: ephys_file ''%s'' must end in ''.mat''.', row_idx, raw_name);
        mat_name = [stem, '.mat'];
    end
end


% =========================================================================
function matches = local_find_exact_mat(root_dir, target_mat_name)
    if isempty(target_mat_name) || ~(ischar(target_mat_name) || isstring(target_mat_name))
        matches = {};
        return;
    end
    target_mat_name = char(target_mat_name);
    search_dirs = {root_dir};
    entries = dir(root_dir);
    for iE = 1:numel(entries)
        if entries(iE).isdir && ~ismember(entries(iE).name, {'.', '..'})
            search_dirs{end+1} = fullfile(root_dir, entries(iE).name); %#ok<AGROW>
        end
    end
    matches = {};
    for iD = 1:numel(search_dirs)
        cand = fullfile(search_dirs{iD}, target_mat_name);
        if exist(cand, 'file') == 2
            matches{end+1} = cand; %#ok<AGROW>
        end
    end
    matches = unique(matches, 'stable');
end


% =========================================================================
function op = local_cleanup_iter_fields(op)
    for fn = {'task', 'run'}
        if isfield(op, fn{1}), op = rmfield(op, fn{1}); end
    end
end
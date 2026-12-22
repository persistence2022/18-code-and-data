function report = run_supplementary(action, varargin)

if nargin == 0, action = 'help'; end
action = validatestring(char(action), {'help','configuration','verify_modules','blocks','native-blocks','fields','plots', ...
    'native-smoke','native-hardening','weld','frozen-control','scalar-selection','scalar-sensitivity','scalar-study','absorption','sampling','support-history','replay','transport','holds','branches','enclosure','direct','power','intervals','draw-bounds','controls','draw-controls', ...
    'history-analysis','history-timing','plate-timing','release-observations','transport-stalls','deposition','deposition-control','deposition-native','paired-increments','weld-bridge','weld-increments','weld-observations','history-summary','history-figures'});
here = fileparts(mfilename('fullpath'));
comp = fullfile(here,'Computation');
oldPath = path; oldDir = pwd; oldRng = rng;
guard = onCleanup(@()restore_session(oldPath,oldDir,oldRng));

cd(here); addpath(comp,'-begin'); clear project_config run_project
assert_origin('project_config',comp);
cfg = project_config();
report = [];
switch action
    case 'help'
        fprintf(['run_supplementary(''configuration'')\n' ...
            'run_supplementary(''history-analysis'', work, cases, action)\n' ...
            'run_supplementary(''history-timing'', work, cases, repetitions)\n' ...
            'run_supplementary(''plate-timing'', work, repetitions, stop)\n' ...
            'run_supplementary(''release-observations'', output, deposition, phase)\n' ...
            'run_supplementary(''transport-stalls'', work, ids)\n' ...
            'run_supplementary(''deposition'', work, methods, stop, observations)\n' ...
            'run_supplementary(''deposition-control'', work, ids, stop, deposition)\n' ...
            'run_supplementary(''deposition-native'', job, launcher, work, mode, stop)\n' ...
            'run_supplementary(''paired-increments'', work, launcher, family, denominators, mode)\n' ...
            'run_supplementary(''weld-bridge'', work, launcher, cases, mode)\n' ...
            'run_supplementary(''weld-increments'', parent, work, launcher, tags)\n' ...
            'run_supplementary(''weld-observations'', freshOutput)\n' ...
            'run_supplementary(''history-summary'', freshOutput)\n' ...
            'run_supplementary(''history-figures'', freshOutput)\n' ...
            'run_supplementary(''blocks'', freshOutput)\n' ...
            'run_supplementary(''native-hardening'', freshOutput)\n' ...
            'run_supplementary(''native-blocks'', freshOutput)\n' ...
            'run_supplementary(''fields'', freshOutput)\n' ...
            'run_supplementary(''plots'', freshOutput)\n' ...
            'run_supplementary(''verify_modules'', freshOutput)\n' ...
            'run_supplementary(''native-smoke'', output, ''run''|''checkpoint'')\n' ...
            'run_supplementary(''weld'', caseID, output, launcher, mode)\n' ...
            'run_supplementary(''absorption'', freshOutput)\n' ...
            'run_supplementary(''transport'', freshOutput, blockDirectory)\n' ...
            'run_supplementary(''holds'', freshOutput, blockDirectory)\n' ...
            'run_supplementary(''branches'', freshOutput)\n' ...
            'run_supplementary(''replay'', freshOutput)\n' ...
            'run_supplementary(''support-history'', freshOutput)\n' ...
            'run_supplementary(''sampling'', freshOutput)\n' ...
            'run_supplementary(''scalar-study'', freshOutput)\n' ...
            'run_supplementary(''scalar-sensitivity'', freshOutput)\n' ...
            'run_supplementary(''scalar-selection'', freshOutput)\n' ...
            'run_supplementary(''frozen-control'', freshOutput, ''prepare''|''verify_dependencies''|''accuracy''|''refinement''|''timing'')\n' ...
            'run_supplementary(''enclosure'', freshOutput, cases)\n' ...
            'run_supplementary(''direct'', freshOutput, cases)\n' ...
            'run_supplementary(''power'', freshOutput)\n' ...
            'run_supplementary(''intervals'', freshOutput, resultFolder, directFolder)\n' ...
            'run_supplementary(''draw-bounds'', freshOutput, resultFolder)\n' ...
            'run_supplementary(''controls'', freshOutput, cases)\n' ...
            'run_supplementary(''draw-controls'', freshOutput, controlsFolder)\n' ...
            'Outputs must be outside this Companion directory. See Run_Guide.md.\n']);
    case {'history-analysis','history-timing','plate-timing','release-observations','transport-stalls','deposition','deposition-control','deposition-native','weld-observations','history-figures','history-summary'}
        parent = fullfile(here,'Enclosure');
        ext = fullfile(parent,'Complement');
        addpath(cfg.code3d,parent,ext,'-begin')
        clear_module_functions(cfg.code3d);clear_module_functions(parent);clear_module_functions(ext)
        assert_origin('history_study',ext)
        assert_origin('stress_envelope',parent)
        assert_origin('run_micro_newton_reuse',cfg.code3d)
        switch action
            case 'deposition'
                out=owned_output(argument(varargin,1,''),here,action);
                methods=string(argument(varargin,2,["Reference","Auxiliary","Fine","Endpoint","Grouped","GroupedFine","Thermal","ThermalFine"]));
                stop=argument(varargin,3,384);
                entries=fullfile(out,'Deposition');checks=fullfile(out,'BirthTests');
                assert(isscalar(stop)&&stop>=2&&stop<=384)
                report=struct;
                if ~isequal(methods,"analyse")
                    report.elastic=growth_tests(checks);
                    report.balls=rms_checks(checks);
                    report.segment=segment_checks(checks);
                    report.thermal=curvature_checks(checks);
                    for method=methods(:)'
                        report.(method)=growth_path(entries,method,stop);
                    end
                end
                if (numel(methods)==8 && stop==384)||isequal(methods,"analyse")
                    report.decisions=growth_study(entries,argument(varargin,4,fullfile(ext,'Results')));
                end

            case 'plate-timing'
                out=owned_output(argument(varargin,1,''),here,action);
                report=plate_durations(out,argument(varargin,2,1:6),argument(varargin,3,384));
            case 'release-observations'
                out=owned_output(argument(varargin,1,''),here,action);
                cases=external_path(argument(varargin,2,''),here);
                inc=fullfile(cases,'Deposition');phase=string(argument(varargin,3,'both'));
                assert(isscalar(phase)&&ismember(phase,["both","select","transfer"]))
                report=struct;
                if phase~="transfer"
                    report.visibility=release_slices(inc,out);
                end
                report.channels=probe_channels(inc,out,phase);
                if phase~="select",report.sections=channel_section(out);end
            case 'transport-stalls'
                out=owned_output(argument(varargin,1,''),here,action);
                report=carry_study(out,argument(varargin,2,1:6));
            case 'deposition-control'
                out=owned_output(argument(varargin,1,''),here,action);
                whichSet=argument(varargin,2,1:12);
                steps=argument(varargin,3,384);
                if isequal(string(whichSet),"analyse")
                    cases=external_path(argument(varargin,4,''),here);
                    report=plate_comparison(out,fullfile(cases,'Deposition'));
                    interface_path(out,13,157);
                    transport_event(out,out);
                else
                    report=interface_path(out,whichSet,steps);
                end
            case 'deposition-native'
                job=external_path(argument(varargin,1,''),here);
                target=external_path(argument(varargin,3,''),here);
                report=growth_native(job,argument(varargin,2,cfg.launcher),fullfile(target,'Deposition'), ...
                    argument(varargin,4,'run'),argument(varargin,5,384));
            case 'history-analysis'
                out = owned_output(argument(varargin,1,''),here,action);
                report = history_study(out,argument(varargin,2,1:20),argument(varargin,3,'all'));
            case 'history-timing'
                out = owned_output(argument(varargin,1,''),here,action);
                report = decision_time(out,argument(varargin,2,[6 11 14 7]),argument(varargin,3,6));
            case 'weld-observations'
                out = new_output(argument(varargin,1,''),here,action);
                data = argument(varargin,2,fullfile(ext,'Physical'));
                if numel(varargin)>2,report=weld_comparison(out,data,varargin{3});else,report=weld_comparison(out,data);end
            case 'history-figures'
                out = new_output(argument(varargin,1,''),here,action);
                src = argument(varargin,2,fullfile(ext,'Results'));
                history_figures(out,src,argument(varargin,3,[]));report=out;
            case 'history-summary'
                out = new_output(argument(varargin,1,''),here,action);
                src = argument(varargin,2,fullfile(ext,'Results'));
                report = history_summary(src,out);
        end
    case 'paired-increments'
        port=fullfile(here,'Portable_Weld_Replay');
        addpath(port,'-begin');clear paired_increments weld_replay
        assert_origin('paired_increments',port);
        out=external_path(argument(varargin,1,''),here);
        report=paired_increments(out,argument(varargin,2,cfg.launcher),argument(varargin,3,'Bilateral'),argument(varargin,4,[2 32 64]),argument(varargin,5,'run'));
    case 'weld-bridge'
        out=external_path(argument(varargin,1,''),here);
        ext=fullfile(here,'Enclosure','Complement');
        addpath(cfg.code3d,ext,'-begin');clear bridge_native weld_history
        assert_origin('bridge_native',ext);
        report=bridge_native(out,argument(varargin,2,cfg.launcher),argument(varargin,3,11:15),argument(varargin,4,'run'));
        if ~isempty(report),writetable(report,fullfile(out,'native_stress.csv'));end
    case 'weld-increments'
        addpath(fullfile(here,'Portable_Weld_Replay'),'-begin');clear weld_replay run_contact_refinement
        assert_origin('weld_replay',fullfile(here,'Portable_Weld_Replay'))
        first=external_path(argument(varargin,1,''),here);
        out=external_path(argument(varargin,2,''),here);
        if numel(varargin)>3
            report=run_contact_refinement(first,out,argument(varargin,3,cfg.launcher),string(varargin{4}));
        else
            report=run_contact_refinement(first,out,argument(varargin,3,cfg.launcher));
        end
    case 'configuration'
        report = package_configuration(here,cfg);
        disp(report);
    case 'native-hardening'
        out=new_output(argument(varargin,1,''),here,action);
        assert(isfile(cfg.launcher),'Set WELD_ABAQUS_LAUNCHER to an installed Abaqus launcher.')
        deps=source_manifest({cfg.code3d,cfg.abaqus_environment,fullfile(comp,'project_config.m')},here);
        addpath(cfg.code3d,'-begin');clear_module_functions(cfg.code3d);
        assert_origin('run_native_hardening_checks',cfg.code3d);
        report=run_native_hardening_checks(cfg,out);
        assert_manifest_unchanged(deps,here);
    case {'blocks','native-blocks'}
        out=new_output(argument(varargin,1,''),here,action);
        bench=fullfile(comp,'04_Abaqus','Runs','Benchmark');
        deps=source_manifest({bench,cfg.code3d,fullfile(comp,'02_Code'),fullfile(comp,'run_project.m'),fullfile(comp,'project_config.m'),fullfile(here,'native_blocks.m')},here);
        if strcmp(action,'blocks')
            work=fullfile(out,'Computation');
            mkdir(work);
            copyfile(fullfile(comp,'run_project.m'),work);
            copyfile(fullfile(comp,'project_config.m'),work);
            copy_folder(fullfile(comp,'02_Code'),fullfile(work,'02_Code'));
            copy_folder(bench,fullfile(work,'04_Abaqus','Runs','Benchmark'));
            copy_folder(cfg.code3d,fullfile(work,'09_Extension_3D','Code'));
            cd(work);
            addpath(work,'-begin');clear run_project project_config
            clear_module_functions(cfg.code3d);
            assert_origin('run_project',work);
            report=run_project('reproduce3d',fullfile(work,'Calculation'));
        else
            addpath(cfg.code3d,'-begin');clear_module_functions(cfg.code3d);
            assert_origin('brick_model',cfg.code3d);
            report=native_blocks(cfg,bench,out);
        end
        assert_manifest_unchanged(deps,here);
    case 'absorption'
        out=new_output(argument(varargin,1,''),here,action);
        assert_origin('absorption_study',here);
        report=absorption_study(here,out);
    case {'transport','holds','branches'}
        out=new_output(argument(varargin,1,''),here,action);
        theory='10_Extension_Theory'; base='09_Extension_3D';
        root=fullfile(out,'Computation'); local=fullfile(root,theory);
        codes=fullfile(local,'matlab');
        copy_folder(fullfile(comp,theory,'matlab'),codes);
        addpath(codes,'-begin');clear_module_functions(codes);
        if strcmp(action,'branches')
            copy_folder(fullfile(comp,'02_Code','matlab'),fullfile(root,'02_Code','matlab'));
            copy_folder(fullfile(comp,'11_Extension_Control','matlab'),fullfile(root,'11_Extension_Control','matlab'));
            actions={'verify_path_defect','run_gauss_path_diagnostic'};
        else
            source=char(argument(varargin,2,''));
            assert(~isempty(source) && isfolder(source),'Pass the directory returned by the blocks action.');
            results=fullfile(source,'Results');
            src=dir(fullfile(source,'Code','*.m'));
            assert(~isempty(src));
            for k=1:numel(src)
                f=src(k).name;
                assert(strcmp(hash_file(fullfile(source,'Code',f)),hash_file(fullfile(cfg.code3d,f))),'Inconsistent block source %s',f)
            end
            copy_folder(cfg.code3d,fullfile(root,base,'Code'));
            if strcmp(action,'transport')
                parts={'Controller96','StatePaths','TargetedIntervention'};
                actions={'diagnose_macro_roots','run_3d_propagation_diagnostic','export_signed_component_metrics','interval_interaction'};
            else
                parts={'IdleEquivalence','EventAlignmentDevelopment'};
                actions={'hold_contrasts','hold_states','segment_contrasts'};
            end
            for k=1:numel(parts)
                copy_folder(fullfile(results,parts{k}),fullfile(root,base,'Results',parts{k}));
            end
        end
        for k=1:numel(actions)
            assert_origin(actions{k},codes);
            feval(actions{k});
        end
        report=local;
    case 'replay'
        out=new_output(argument(varargin,1,''),here,action);
        assert_origin('replay_modes',here);
        report=replay_modes(here,out);
    case 'support-history'
        out=new_output(argument(varargin,1,''),here,action);
        assert_origin('support_history',here);
        report=support_history(here,out,varargin{2:end});
    case 'sampling'
        out=new_output(argument(varargin,1,''),here,action);
        assert_origin('stress_sampling',here);
        report=stress_sampling(here,out);
    case {'fields','plots'}
        out=new_output(argument(varargin,1,''),here,action);
        report=article_fields(here,out,action);
    case 'verify_modules'
        out = new_output(argument(varargin,1,''),here,'verify_modules');
        work = fullfile(out,'Work'); mkdir(work);
        copy_folder(fullfile(comp,'02_Code','matlab'),fullfile(work,'02_Code','matlab'));
        copy_folder(fullfile(comp,'10_Extension_Theory','matlab'),fullfile(work,'10_Extension_Theory','matlab'));
        expected = fullfile(comp,'10_Extension_Theory','exact_counterexamples','rational_expected_numeric.json');
        exactOut = fullfile(work,'10_Extension_Theory','exact_counterexamples'); mkdir(exactOut);
        copyfile(expected,fullfile(exactOut,'rational_expected_numeric.json'));
        copy_folder(fullfile(comp,'11_Extension_Control','matlab'),fullfile(work,'11_Extension_Control','matlab'));
        scalarOut = fullfile(work,'11_Extension_Control','results'); mkdir(scalarOut);
        deps = source_manifest({fullfile(comp,'02_Code','matlab'), ...
            fullfile(comp,'10_Extension_Theory','matlab'),expected, ...
            fullfile(comp,'11_Extension_Control','matlab'),cfg.code3d, ...
            [mfilename('fullpath') '.m']},here);
        write_json(fullfile(out,'input_manifest.json'),deps);
        tensorOut = fullfile(out,'Tensor'); mkdir(tensorOut);
        addpath(cfg.code3d,'-begin'); clear_module_functions(cfg.code3d);
        assert_origin('precheck_history_fe',cfg.code3d);
        tensor = precheck_history_fe(tensorOut);
        scalarCode = fullfile(work,'11_Extension_Control','matlab');
        addpath(scalarCode,'-begin'); clear_module_functions(scalarCode);
        assert_origin('verify_extension_solvers',scalarCode);
        verify_extension_solvers();
        scalar = jsondecode(fileread(fullfile(scalarOut,'solver_verification.json')));
        rmpath(scalarCode); clear_module_functions(scalarCode);
        scalarCore = fullfile(work,'02_Code','matlab');
        theoryCode = fullfile(work,'10_Extension_Theory','matlab');
        addpath(scalarCore,'-begin'); addpath(theoryCode,'-begin');
        clear_module_functions(scalarCore); clear_module_functions(theoryCode);
        assert_origin('verify_exact_counterexamples',theoryCode);
        verify_exact_counterexamples();
        exact = jsondecode(fileread(fullfile(exactOut,'matlab_verification.json')));
        assert(strcmp(tensor.status,'PASS') && scalar.all_assertions_passed);
        assert(exact.all_rational_terminal_stresses_verified);
        assert(~exact.cases(3).conditional_recovery_verified && exact.cases(3).branch_violation_count == 8);
        assert_manifest_unchanged(deps,here);
        report = struct('status','PASS','actual_matlab',version,'computer',computer, ...
            'output_directory',out,'tensor',tensor,'scalar',scalar,'exact',exact, ...
            'source_files_unchanged',true,'input_manifest_sha256',hash_file(fullfile(out,'input_manifest.json')), ...
            'scope','Fresh copied scalar and exact-family module checks plus packaged tensor derivative/patch checks. No new FE evaluation or Abaqus solve.', ...
            'stress_units','The *_MPa field names in the normalized three-fibre and two-fibre cases denote normalized stress. The scaled three-fibre case uses MPa.');
        write_json(fullfile(out,'module_verification.json'),report);
    case {'enclosure','direct','power','intervals','draw-bounds','controls','draw-controls'}
        folder = fullfile(here,'Enclosure');
        out = new_output(argument(varargin,1,''),here,action);
        addpath(cfg.code3d,'-begin'); clear_module_functions(cfg.code3d);
        addpath(folder,'-begin'); clear_module_functions(folder);
        assert_origin('run_history_fe',cfg.code3d);
        assert_origin('stress_envelope',folder);
        sources = dir(fullfile(folder,'*.m'));
        names = arrayfun(@(p)fullfile(folder,p.name),sources,'UniformOutput',false);
        signature = source_manifest([names(:)' {cfg.code3d,[mfilename('fullpath') '.m']}],here);
        write_json(fullfile(out,'input_manifest.json'),signature);
        switch action
            case 'enclosure'
                report = run_stress_enclosure(out,argument(varargin,2,1:10));
            case 'controls'
                report = interpolation_controls(out,argument(varargin,2,[1:7 9 10]));
                writetable(report,fullfile(out,'windows.csv'));
            case 'direct'
                report = candidate_replay(out,argument(varargin,2,1:10));
            case 'power'
                checks = verify_enclosure();
                report = power_identity();
                writematrix(checks,fullfile(out,'module.csv'));
                writetable(report,fullfile(out,'power.csv'));
            case 'intervals'
                history = argument(varargin,2,fullfile(folder,'Results'));
                direct = argument(varargin,3,fullfile(folder,'Results','Direct'));
                report = interval_decisions(history,direct);
                writetable(report,fullfile(out,'decisions.csv'));
            case 'draw-controls'
                history = argument(varargin,2,fullfile(folder,'Results','Interpolation'));
                plot_interpolation_controls(history,out);
                report = out;
            case 'draw-bounds'
                history = argument(varargin,2,fullfile(folder,'Results'));
                plot_enclosures(history,out);
                report = out;
        end
        assert_manifest_unchanged(signature,here);
    case 'native-smoke'
        mode = validatestring(char(argument(varargin,2,'run')),{'run','checkpoint'});
        out = owned_output(argument(varargin,1,''),here,'native-smoke');
        assert(isfile(cfg.launcher),'Set WELD_ABAQUS_LAUNCHER to an installed Abaqus launcher.');
        assert(isfile(cfg.abaqus_environment),'Packaged native environment file missing.');
        assert(all(double(cfg.ascii_runtime_parent)<128),'Abaqus runtime parent must be ASCII.');
        addpath(fullfile(comp,'02_Code','matlab'),'-begin');
        clear_module_functions(fullfile(comp,'02_Code','matlab'));
        clear_module_functions(cfg.code3d); clear run_project project_config
        assert_origin('run_project',comp);
        if strcmp(mode,'checkpoint')
            report = run_project('smoke-checkpoint',out);
        else
            report = run_project('smoke',out);
        end
    case 'weld'
        caseID = argument(varargin,1,'plate20_C3D8');
        out = char(argument(varargin,2,''));
        launcher = argument(varargin,3,cfg.launcher);
        mode = validatestring(char(argument(varargin,4,'prepare')),{'verify','prepare','run','export'});
        if ~strcmp(mode,'verify')
            assert(~isempty(out),'Specify an absolute fresh ASCII output directory.');
            out = external_path(out,here);
        end
        weldCode = fullfile(here,'Portable_Weld_Replay');
        addpath(weldCode,'-begin'); clear weld_replay
        assert_origin('weld_replay',weldCode);
        report = weld_replay(caseID,out,launcher,mode);
    case {'scalar-study','scalar-sensitivity'}
        out=new_output(argument(varargin,1,''),here,action);
        source=fullfile(comp,'11_Extension_Control');
        target=fullfile(out,'Work','11_Extension_Control');
        input={fullfile(source,'matlab')};
        folder=fullfile(target,'matlab');
        copy_folder(input{1},folder);
        addpath(folder,'-begin'); clear_module_functions(folder);
        assert_origin('run_extension',folder);
        if strcmp(action,'scalar-sensitivity')
            input{2}=fullfile(source,'results','evaluation');
            input{3}=fullfile(source,'results','development','selected_settings.csv');
            copy_folder(input{2},fullfile(target,'results','evaluation'));
            mkdir(fullfile(target,'results','development'));
            copyfile(input{3},fullfile(target,'results','development','selected_settings.csv'));
        end
        deps=source_manifest(input,here);
        if strcmp(action,'scalar-study')
            run_extension('space_pilot');
            run_extension('space_refinement');
            run_extension('development');
            run_extension('freeze');
            run_extension('evaluation');
            run_extension('reference_audit');
        else
            run_controller_evaluation('verify_dependencies');
        end
        run_extension('posthoc');
        report=readtable(fullfile(target,'results','posthoc','equivalent_history_pairs.csv'));
        assert(height(report)==56)
        assert_manifest_unchanged(deps,here);
    case 'scalar-selection'
        out = new_output(argument(varargin,1,''),here,action);
        src = fullfile(comp,'11_Extension_Control','matlab');
        target = fullfile(out,'Work','11_Extension_Control');
        deps=source_manifest({src},here);
        folder=fullfile(target,'matlab');
        copy_folder(src,folder);
        addpath(folder,'-begin');clear_module_functions(folder);
        assert_origin('run_controller_development',folder);
        run_controller_development();
        freeze_controller_evaluation();
        report=readtable(fullfile(target,'results','development','selected_settings.csv'));
        assert(height(report)==12);
        assert_manifest_unchanged(deps,here);
    case 'frozen-control'
        mode = validatestring(char(argument(varargin,2,'prepare')),{'prepare','verify_dependencies','accuracy','refinement','timing'});
        out = new_output(argument(varargin,1,''),here,'frozen-control');
        work = fullfile(out,'Work'); mkdir(work);
        source = fullfile(comp,'11_Extension_Control');
        target = fullfile(work,'11_Extension_Control');
        copy_folder(fullfile(source,'matlab'),fullfile(target,'matlab'));
        copy_folder(fullfile(source,'results','evaluation'),fullfile(target,'results','evaluation'));
        deps = source_manifest({fullfile(source,'matlab'),fullfile(source,'results','evaluation')},here);
        write_json(fullfile(out,'input_manifest.json'),deps);
        addpath(fullfile(target,'matlab'),'-begin'); clear_module_functions(fullfile(target,'matlab'));
        assert_origin('run_controller_evaluation',fullfile(target,'matlab'));
        run_controller_evaluation('verify_dependencies');
        if strcmp(mode,'accuracy'), run_controller_evaluation('accuracy'); end
        if strcmp(mode,'refinement'), run_controller_evaluation('reference_audit'); end
        if strcmp(mode,'timing'), run_controller_evaluation('timing'); end
        assert_manifest_unchanged(deps,here);
        report = struct('status','PREPARED_DEPENDENCIES_VERIFIED','mode',mode, ...
            'actual_matlab',version,'output_directory',out,'working_module',target, ...
            'original_package_unchanged',true,'evaluation_executed',any(strcmp(mode,{'accuracy','refinement','timing'})), ...
            'cache_policy','Original frozen protocol and implementation hashes are preserved. Accuracy validates content-addressed caches and computes missing or changed-key outcomes only in this working copy.');
        if strcmp(mode,'accuracy')
            report.status = 'ACCURACY_COMPLETED';
            report.accuracy = jsondecode(fileread(fullfile(target,'results','evaluation','accuracy_summary.json')));
        end
        if strcmp(mode,'refinement'),report.status='REFINEMENT_COMPLETE';end
        if strcmp(mode,'timing'),report.status='TIMING_COMPLETE';end
        write_json(fullfile(out,'frozen_control_report.json'),report);
end
end

function value = argument(args,n,default)
if numel(args) < n || isempty(args{n}), value = default; else, value = args{n}; end
end
function out = external_path(value,here)
value = char(value);
assert(java.io.File(value).isAbsolute(),'Supplementary:absoluteOutput','Use an absolute output directory.');
out = char(java.io.File(value).getCanonicalPath());
base = char(java.io.File(here).getCanonicalPath());
assert(~strcmpi(out,base) && ~startsWith(lower(out),[lower(base) filesep]), ...
    'Supplementary:protectedPackage','Output must be outside the Companion package.');
end
function out = new_output(value,here,action)
if isempty(value), value = tempname; end
out = external_path(value,here);
assert(~isfolder(out) && ~isfile(out),'Supplementary:freshOutput','Output already exists. Use a fresh directory.');
mkdir(out);
write_json(fullfile(out,'supplementary_output.json'),struct('action',action,'entry_sha256',hash_file([mfilename('fullpath') '.m'])));
end
function out = owned_output(value,here,action)
assert(~isempty(value),'Specify the output directory.');
out = external_path(value,here);
if ~isfolder(out) && ~isfile(out)
    out = new_output(out,here,action);
else
    marker = fullfile(out,'supplementary_output.json');
    assert(isfile(marker),'Supplementary:notOwned','Existing output was not created by this entry.');
    m = jsondecode(fileread(marker));
    assert(strcmp(m.action,action) && strcmp(m.entry_sha256,hash_file([mfilename('fullpath') '.m'])), ...
        'Supplementary:entryChanged','Use a fresh directory after changing this entry.');
end
end
function copy_folder(source,target)
assert(isfolder(source),'Missing source directory %s',source);
parent = fileparts(target); if ~isfolder(parent), mkdir(parent); end
[ok,msg] = copyfile(source,target); assert(ok,msg);
end
function clear_module_functions(folder)
files = dir(fullfile(folder,'*.m'));
for k=1:numel(files), [~,name] = fileparts(files(k).name); clear(name); end
end
function assert_origin(name,folder)
assert(strcmpi(which(name),fullfile(folder,[name '.m'])), ...
    'Supplementary:shadowedFunction','Unexpected function resolution for %s',name);
end
function restore_session(oldPath,oldDir,oldRng)
path(oldPath); cd(oldDir); rng(oldRng);
end
function report = package_configuration(here,cfg)
relative = {'stress_sampling.m','absorption_study.m','replay_modes.m', ...
    'Computation/10_Extension_Theory/matlab/interval_interaction.m', ...
    'Computation/10_Extension_Theory/matlab/segment_contrasts.m', ...
    'article_fields.m','native_blocks.m', ...
    'Computation/04_Abaqus/Runs/Benchmark/solid_ref_snapshots.csv', ...
    'Computation/04_Abaqus/Runs/Benchmark/solid_refined_dt_snapshots.csv', ...
    'Computation/run_project.m','Computation/project_config.m', ...
    'Computation/02_Code/matlab/run_acceptance_smoke.m', ...
    'Computation/09_Extension_3D/Code/precheck_history_fe.m', ...
    'Computation/09_Extension_3D/Code/run_native_hardening_checks.m', ...
    'Computation/10_Extension_Theory/matlab/verify_exact_counterexamples.m', ...
    'Computation/10_Extension_Theory/exact_counterexamples/rational_expected_numeric.json', ...
    'Computation/11_Extension_Control/matlab/verify_extension_solvers.m', ...
    'Computation/11_Extension_Control/results/evaluation/frozen_protocol.json', ...
    'Computation/11_Extension_Control/results/evaluation/dependency_manifest.json', ...
    'Enclosure/run_stress_enclosure.m','Enclosure/interval_decisions.m', ...
    'Enclosure/verify_enclosure.m','Enclosure/plot_enclosures.m','Enclosure/interpolation_controls.m', ...
    'Enclosure/projected_cost.m','Enclosure/Complement/history_study.m', ...
    'Enclosure/Complement/growth_path.m','Enclosure/Complement/growth_analysis.m','Enclosure/Complement/growth_native.m', ...
    'Enclosure/Complement/rms_ball.m','Enclosure/Complement/Growth/heating_events.csv','Enclosure/Complement/Growth/nodal_temperatures.bin', ...
    'Enclosure/Complement/plate_durations.m','Enclosure/Complement/activation_summary.m', ...
    'Enclosure/Complement/plate_comparison.m','Enclosure/Complement/carry_study.m','Enclosure/Complement/interface_path.m', ...
    'Enclosure/Complement/angle_bounds.m','Enclosure/Complement/probe_channels.m','Enclosure/Complement/release_slices.m', ...
    'Enclosure/Complement/common_footprint.m','Enclosure/Complement/weld_comparison.m','Enclosure/Complement/weld_history.m', ...
    'Portable_Weld_Replay/run_contact_refinement.m', ...
    'Portable_Weld_Replay/weld_replay.m','Portable_Weld_Replay/cases.json'};
present = cellfun(@(p)isfile(fullfile(here,p)),relative);
assert(all(present),'Packaged action dependency is missing.');
manifest = jsondecode(fileread(fullfile(here,'Portable_Weld_Replay','cases.json')));
report = struct('package_root',here,'actual_matlab',version,'computer',computer, ...
    'matlab_license_test',logical(license('test','MATLAB')), ...
    'configuration',cfg,'required_files',{relative},'files_present',present, ...
    'weld_case_ids',{{manifest.cases.id}},'launcher_file_exists',isfile(cfg.launcher), ...
    'native_environment_exists',isfile(cfg.abaqus_environment), ...
    'native_license_tested_this_call',false, ...
    'write_policy','Fresh output/work copies outside Companion. Native smoke tests and history analysis can resume their own output on unchanged inputs.');
end
function rows = source_manifest(paths,root)
rows = struct('relative_path',{},'sha256',{});
for k=1:numel(paths)
    if isfolder(paths{k})
        d = dir(fullfile(paths{k},'**','*')); d = d(~[d.isdir]);
        files = arrayfun(@(x)fullfile(x.folder,x.name),d,'UniformOutput',false);
    else
        files = paths(k);
    end
    for j=1:numel(files)
        p=files{j}; relative=p(numel(root)+2:end);
        rows(end+1)=struct('relative_path',strrep(relative,'\','/'),'sha256',hash_file(p));
    end
end
end
function assert_manifest_unchanged(rows,root)
for k=1:numel(rows)
    p=fullfile(root,rows(k).relative_path);
    assert(isfile(p)&&strcmp(hash_file(p),rows(k).sha256),'Packaged input changed during execution: %s',p);
end
end
function s = hash_file(p)
fid=fopen(p,'rb'); assert(fid>=0,'Cannot read %s',p); clean=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true
    b=fread(fid,1048576,'*uint8'); if isempty(b),break;end
    md.update(typecast(b,'int8'));
end
s=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
function write_json(p,value)
fid=fopen(p,'w','n','UTF-8'); assert(fid>=0); clean=onCleanup(@()fclose(fid));
fprintf(fid,'%s\n',jsonencode(value,PrettyPrint=true));
end

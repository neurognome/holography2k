%%
addpath(genpath('C:\Users\Res_Imaging\Documents\MATLAB\msocket'));
comm = HolochatInterface('si');

%%
hSI = evalin('base','hSI');
global autoCalibPlaneToUse

autoCalibPlaneToUse = 0;

hSI.hBeams.pzAdjust = scanimage.types.BeamAdjustTypes.None; % changed KS 02Jun2023
hSI.hBeams.pzFunction = {@autoCalibSIPowerFun}; % changed KS 02Jun2023

hSI.hStackManager.arbitraryZs = [autoCalibPlaneToUse]';
hSI.hStackManager.numVolumes = 10000;
hSI.hStackManager.enable = 1;

hSI.extTrigEnable = 0;


disp('Waiting for cue from HoloComp')
go =1;
while go;
    pause(0.1);
    invar = comm.read(0.1);
    if ~isempty(invar) && ~ischar(invar)
        fprintf(['Update Z Plane ' num2str(invar(1)) ' ']);
        autoCalibPlaneToUse = invar(1);
        
        
        %         disp('Grab')
        %         hSI.acqState
        %
        %         hSI.startGrab();
        %         hSI.acqState
        if invar(2)==0
            hSI.abort();
            disp('Aborted')
        elseif invar(2)==1
            if strcmpi(hSI.acqState,'idle')
                hSI.hBeams.pzFunction= {@autoCalibSIPowerFun} ;
                
                if invar(1)==0
                    hSI.hStackManager.arbitraryZs = [0]'; % 05Jun2023 KKS: not sure if its a new SI thing, but needs it as a column vector
                else
                    hSI.hStackManager.arbitraryZs = [autoCalibPlaneToUse]';
                end
                hSI.startGrab();
                disp('Started')
            else
                hSI.abort();
                hSI.hBeams.pzAdjust = scanimage.types.BeamAdjustTypes.Exponential; 
                hSI.hBeams.pzFunction= {@autoCalibSIPowerFun} ;
                
                if invar(1)==0
                    hSI.hStackManager.arbitraryZs = [5]';
                else
                    hSI.hStackManager.arbitraryZs = [autoCalibPlaneToUse]';
                end
                hSI.startGrab();
                disp('restarted')
            end
        else
            disp('Unrecognized Command')
        end
        
        comm.send('gotit', 'holo');
%         mssend(HoloSocket,'gotit');

        % pause(1)
        %         if invar(2)
        %             hSI.startGrab();
        %         else
        %            hSI.abort();
        %         end
    end
    
    if strcmp(invar,'end')
        disp('end kthx');
        go=0;
        comm.send('kthx', 'holo');
%         mssend(HoloSocket,'kthx');
        hSI.abort();
    end
end

%% step2
disp('Waiting for Auto Command from HoloComp')
go =1;

invar = comm.read(0.1);
while ~isempty(invar)
    invar = comm.read(0.1);
end

while go;
    pause(0.1);
    invar = comm.read(0.1);
 if ~isempty(invar) 
     if strcmp(invar,'end')
        disp('end kthx');
        go=0;
        comm.send('kthx', 'holo');
%         mssend(HoloSocket,'kthx');
        hSI.abort();
     else
         disp('Eval Command Received')
         try
         out = eval(invar);
         catch
             out='No Output';
             try
                 disp(invar);
                 eval(invar);
             catch
                 
                 out='Eval Error';
             end
         end
         if isempty(out)
             out='-';
         end
         disp(out)
         comm.send(out, 'holo');
%          mssend(HoloSocket,out);
     end
 end
end



#/bin/sh

#. environment
#exec 5> debug_output.txt
#BASH_XTRACEFD="5"
set -u
set -e
#set -x 

## Same 48 hours each, just reset it to last midnight...
fcdate=`date -u -d "3 hours ago" +%Y%m%d00`

#fcdate=2026120312
#
fch=`echo $fcdate |cut -b 9-10`

### FIXME Nonsense check..
###if [ $fch -lt 2 ]; then
###  msg="$fch is less than 2 hours since the forecast lead time."
###  msg1="The DWD directory might be updating now. Please try latar."
###    echo $msg
###    echo $msg1
###
###    echo "$msg " | $mail -s "getICON-d2.sh failed  for Bavaria at Haze"  $MAILTO
###fi

# -k to ugnore the failure of ssl sertificte
# curl="curl -s -f --connect-timeout 5 --max-time 10 --retry 5 --retry-delay 2 --retry-max-time 70"
curl="curl -k -s -f --connect-timeout 5 --max-time 10 --retry 5 --retry-delay 2 --retry-max-time 70"


ymdh=`echo $fcdate |cut -b 1-8`
urldate=`date -u -d $ymdh +%Y-%m-%d`T${fch}%3A00




echo  fcdate=$fcdate

urlpref=https://opendata.dwd.de/weather/nwp/v1/m/icon-d2/p


outdir=$ICON_PATH/$fcdate
mkdir -p $outdir


##working directory for temporary files
scratchdir=/tmp/getICON${fcdate}
rm -rf $scratchdir
mkdir -p $scratchdir
cd $scratchdir



ncurls=60

var3d="CLC P QV T TKE U V W"


staticvar="FR_LAKE FR_LAND FR_ICE HSURF SOILTYP PLCOV LAI ROOTDP DEPTH_LK"
staticvarnn="sOILTYP"
staticnotuse="elat elon clat clon"

static3d="HHL"



notuse="
fi #Geopotential at pressure level
relhum  # Rh @pressure level
"

varsfc="ALB_RAD ALHFL_S APAB_S ASHFL_S ASOB_S ASOB_T ASWDIFD_S ASWDIFU_S ASWDIR_S ATHB_S ATHB_T AUMFL_S AVMFL_S C_T_LK CAPE_ML CEILING CIN_ML  CLCH CLCL CLCM CLCT CLCT_MOD CLDEPTH DBZ_850 DBZ_CMAX FRESHSNW GRAU_GSP H_ICE H_ML_LK H_SNOW HBAS_SC HTOP_SC HTOP_DC HZEROCL LPI LPI_MAX MH PMSL PS QV_S RAIN_CON RAIN_GSP RELHUM_2M RHO_SNOW RUNOFF_G RUNOFF_S SDI_2 SNOW_CON SNOW_GSP SNOWC SNOWLMT SYNMSG_BT_CL_IR10.8 SYNMSG_BT_CL_WV6.2 T_2M T_BOT_LK T_G T_ICE T_MNW_LK T_SNOW T_WML_LK TCOND10_MX TCOND_MAX TD_2M TMAX_2M TMIN_2M TOT_PREC TQC TQC_DIA TQG TQI TQI_DIA TQR TQS TQV TQV_DIA TWATER U_10M V_10M VMAX_10M W_I W_SNOW WW Z0 "

varsoil=""
for soillev in 0.0 0.01 0.03 0.09 0.27 0.81 2.43 7.29 ; do ###Layers in soil
  varsoil="$varsoil ${soillev}_W_SO ${soillev}_W_SO_ICE ${soillev}_SMI"
done
for soillev in 0.0 0.005 0.02 0.06 0.18 0.54 1.62 4.86 14.58; do  ##levels in soil
  varsoil="$varsoil ${soillev}_T_SO"
done


pref_static=icon-d2_germany_time-invariant_
pref_3d=icon-d2_germany_model-level_
pref_3dh=icon-d2_germany_hybrid-level_
pref_sfc=icon-d2_germany_single-level_
pref_soil=icon-d2_germany_soil-level_
#cutgrib="cdo sellonlatbox,32.2,43,50.2,62" 

#export https_proxy=http://wwwproxy.fmi.fi:8080
##
##Get Static
filepref=$pref_static
staticfile=$outdir/${filepref}${fcdate}.grib2
if [ ! -f $staticfile ]; then
  for itry in `seq 1 10`; do
    for v in $staticvar; do
      V=$v #`echo $v | tr  '[:lower:]' '[:upper:]'`
      destfile=${filepref}${fcdate}_000_0_${V}.grib2
      [ -s $destfile  ] && continue
      url=$urlpref/$v/r/${urldate}/s/PT000H00M.grib2
      echo "$curl $url -o ${destfile}.tmp && mv ${destfile}.tmp ${destfile} && echo ${destfile} Done, try $itry || echo ${destfile} Failed, try $itry.."
      if [ $itry -eq 10 ]; then 
        >&2 echo "Missing $destfile from $url" 
      fi
    done |xargs -P $ncurls  -I {} sh -c "{}"
    nmsg=`ls ${filepref}${fcdate}_*.grib2| wc -w` 
    if [ $nmsg ==  9 ]; then
      break
    else
      echo  "nfiles =  $nmsg Retry $itry"
    fi
  done
  if [ $itry -ge 9 ]; then
    msg="Failed static after 9 tries"
    echo $msg
    echo "$msg " | $mail -s "getICON-d2.sh failed  for Bavaria at Haze"  $MAILTO
    exit 255
  fi
  cat ${filepref}${fcdate}_*.grib2 > $staticfile.tmp
  mv $staticfile.tmp $staticfile
  rm ${filepref}${fcdate}_*.grib2
fi

steplist="`seq -f %03.0f 1 48`"
#steplist="`seq -f %03.0f 1 12`"
#steplist="001 002 003 "

for step in $steplist; do
  file3d=$outdir/${pref_3d}${fcdate}+${step}.grib2
  if [ ! -f $file3d ]; then 
    echo Getting stuff to `pwd`
    for itry in `seq 1 10`; do
      for v in $var3d; do
        V=$v #`echo $v | tr  '[:lower:]' '[:upper:]'`
        maxlev=65
        [ "$V" == "W" ] && maxlev=66
        for lev in `seq 1 $maxlev`; do
          destfile=${pref_3d}${fcdate}_${step}_${lev}_${V}.grib2
          [ -s $destfile  ] && continue
#          https://opendata.dwd.de/weather/nwp/v1/m/icon-d2/p/CLC/lvt1/150/lv1/13/r/2026-12-03T21%3A00/s/PT002H00M.grib2
          url=$urlpref/$v/lvt1/150/lv1/${lev}/r/${urldate}/s/PT${step}H00M.grib2
          patchfile=$scriptdir/`basename ${destfile}`
          [ -f $patchfile ] && cp $patchfile ${destfile} && continue ### FIXME A hook to pick up a patch from $scriptdir Stil uses BZ2
# patch for missing file           
#          if [ $itry -gt 3 ]; then 
#            if [ $destfile == "icon-d2_germany_regular-lat-lon_model-level_2021102003_015_63_tke.grib2" ]; then
#              moldfile=icon-d2_germany_regular-lat-lon_model-level_2021102003_015_62_tke.grib2
#              destbase=`basename  $destfile` 
#              echo "lbzip2 -dc $moldfile > delme && grib_set -s scaledValueOfFirstFixedSurface=63  delme $destbase && lbzip2 $destbase  && rm delme && echo Recovered $destfile"
#              continue
#            fi
#          fi 
          echo "$curl $url -o ${destfile}.tmp && mv ${destfile}.tmp ${destfile} && echo ${destfile} Done, try $itry || echo ${destfile} Failed, try $itry.."
          if [ $itry -eq 10 ]; then 
            >&2 echo "Missing $patchfile from $url" 
          fi
        done
      done | xargs -P $ncurls -I {}  sh -c "{}" || echo Some curls for $file3dh failed
      
      nmsg=`ls ${pref_3d}${fcdate}_${step}_*.grib2|wc -w`
      if [ $nmsg ==  521 ]; then
        break
      else
        echo  "nmsg =  $nmsg  iSleeping 10s bfore etry $itry"
        sleep 10
      fi
      # nmsg=`grib_ls $file3d.tmp |grep "total messages" |awk '{print $1;}'`
    done
    if [ $itry -ge 9 ]; then
      msg="Failed 3D after 9 tries"
      echo $msg
      echo "$msg " | $mail -s "getICON-d2.sh failed  for Bavaria at Haze"  $MAILTO
      exit 255
    fi
    cat ${pref_3d}${fcdate}_${step}_*.grib2 >$file3d.tmp
    mv $file3d.tmp $file3d
    rm ${pref_3d}${fcdate}_${step}_*.grib2
  fi

  filepref=$pref_sfc
  filesfc=$outdir/${filepref}${fcdate}+${step}.grib2
  if [ ! -f $filesfc ]; then
    for itry in `seq 1 10`; do
      for v in $varsfc; do
        destfile=${filepref}${fcdate}_${step}_2d_${v}.grib2
        [ -s $destfile ] && continue
        url=$urlpref/$v/r/${urldate}/s/PT${step}H00M.grib2
        echo "$curl $url -o $destfile.tmp && mv ${destfile}.tmp ${destfile}"
        if [ $itry -eq 10 ]; then 
          >&2 echo "Missing $destfile from $url" 
        fi
      done | xargs -P $ncurls -I {} sh -c "{}" || echo Some curls for $filesfc failed
      nmsg=`ls ${filepref}${fcdate}_${step}_*.grib2|wc -w`
      if [ $nmsg ==  83 ]; then
        break
      else
        echo  "nmsg_sfc =  $nmsg Retry $itry"
      fi
      # nmsg=`grib_ls $file3d.tmp |grep "total messages" |awk '{print $1;}'`
    done
    if [ $itry -ge 9 ]; then
      msg="Failed sfc after 9 tries"
      echo $msg
      echo "$msg " | $mail -s "getICON-d2.sh failed  for Bavaria at Haze"  $MAILTO
      exit 255
    fi
    cat  ${filepref}${fcdate}_*.grib2 > $filesfc.tmp
    mv $filesfc.tmp $filesfc
    rm ${filepref}${fcdate}_*.grib2
  fi


  filepref=$pref_soil
  filesoil=$outdir/${filepref}${fcdate}+${step}.grib2
  if [ ! -f $filesoil ]; then
    for itry in `seq 1 10`; do
      for v in $varsoil; do
        destfile=${filepref}${fcdate}_${step}_${v}.grib2
        vtmp=`echo $v| sed -e 's/.*_W_SO/W_SO/' -e 's/.*_T_SO/T_SO/' -e 's/.*_SMI/SMI/' `  ##Cut soil level from varname
        lev=`echo $v| sed -e 's/_.*//'`
#        https://opendata.dwd.de/weather/nwp/v1/m/icon-d2/p/T_SO/lvt1/106/lv1/1.62/r/2026-12-03T18%3A00/s/PT001H00M.grib2
        url=$urlpref/$vtmp/lvt1/106/lv1/${lev}/r/${urldate}/s/PT${step}H00M.grib2
        [ -f $destfile ] && continue
        echo "$curl $url -o $destfile.tmp && mv ${destfile}.tmp ${destfile}"
        if [ $itry -eq 10 ]; then 
          >&2 echo "Missing $destfile from $url" 
        fi

      done | xargs -P $ncurls -I {} sh -c "{}" || echo Some curls for $filesoil failed

      nmsg=`ls ${filepref}${fcdate}_${step}_*.grib2|wc -w`
      if [ $nmsg == 33 ]; then
        break
      else
        echo  "nmsg_soil =  $nmsg Retry $itry"
      fi
      # nmsg=`grib_ls $file3d.tmp |grep "total messages" |awk '{print $1;}'`

    done
    if [ $itry -ge 9 ]; then
      msg="Failed soil after 9 tries"
      echo $msg
      echo "$msg " | $mail -s "getICON-d2.sh failed  for Bavaria at Haze"  $MAILTO
      exit 255
    fi
   
    cat ${filepref}${fcdate}_*.grib2 >$filesoil.tmp
    mv $filesoil.tmp $filesoil
    rm ${filepref}${fcdate}_*.grib2 
  fi
done
echo Cleanup..
cd $scriptdir
rm -rvf $scratchdir
echo Done! 
exit 0

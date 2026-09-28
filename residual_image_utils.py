import math
import matplotlib.pyplot as plt
import matplotlib
from matplotlib.colors import LogNorm
import numpy as np
from astropy.io import fits
matplotlib.rcParams.update({'font.size': 12})
matplotlib.rcParams["figure.figsize"] = [12.8, 9.6]  # default= [6.4, 4.8]

def readDataFromFitsFile(fname):
    """Read residual image products from a FITS file."""
    with fits.open(fname) as hdul: 
        number_of_images = len(hdul)
        for i in range(1,number_of_images):
            data = hdul[i].data
            if(i==1):
                fluxMap=np.transpose(data)
            elif(i==2):
                fluxErrorMap=np.transpose(data)
            elif(i==3):
                NobsMap=np.transpose(data)
            elif(i==4):
                SegregationMask=np.transpose(data)
            #
    #
    # unwrap -> 1d 
    nside = 102
    flux = np.zeros(nside*nside)
    error = np.zeros(nside*nside)
    nobs = np.zeros(nside*nside)
    mask = np.zeros(nside*nside)
    #
    index=0
    for i in range(nside):
        for j in range(nside):
            #
            flux[index]=fluxMap[i][j]
            error[index]=fluxErrorMap[i][j]
            nobs[index]=NobsMap[i][j]
            mask[index]=SegregationMask[i][j]
            index+=1
    #
    poslat, poslong = getResidualImagePositionOffsets()
    #
    # construct dictionary object for use with stats methods
    my_data = dict([('poslat',poslat),
                    ('poslong',poslong),
                    ('flux',flux), 
                    ('error',error),
                    ('nobs',nobs),
                    ('mask',mask),
                    ('nside',nside)])
    return my_data

def plotMe(mydata, snr_threshold=15.0,cmap='magma_r'):
    """Plot residual image products."""
    nside=mydata.get('nside')
    #        
    xlab="(RA-$\\mathrm{RA}_p$) x Cos($\\mathrm{Dec}_p$) (arcsec)"
    ylab="Dec - $\\mathrm{Dec}_p$ (arcsec)"
    #
    # 'loosely dashed' --> linestyle=(0, (5, 10))
    loosely_dashed = (0, (5, 30))
    loosely_dashed_offset = (15, (5, 30))
    tl=1.0
    # 
    pLat=mydata.get('poslat')
    pLong=mydata.get('poslong')
    vals=mydata.get('flux')
    error=mydata.get('error')
    mask=mydata.get('mask')
    nobs=mydata.get('nobs')
    #
    posLat=np.zeros((nside,nside))
    posLong=np.zeros((nside,nside))
    mapvals=np.zeros((nside,nside))
    snrvals=np.zeros((nside,nside))
    maskvals=np.zeros((nside,nside))
    nobsvals=np.zeros((nside,nside))
    #
    index=0
    for i in range(nside):
        for j in range(nside):
            posLong[i][j]=pLong[index]
            posLat[i][j]=pLat[index]
            mapvals[i][j]=vals[index]
            maskvals[i][j]=mask[index]
            nobsvals[i][j]=nobs[index]
            #
            if((error[index]==0)):
                mapvals[i][j]=np.nan
            else:
                snrvals[i][j]=vals[index]/error[index]
            #
            index+=1

    #    
    plt.subplot(2,2,1)
    #
    pts = np.where(snrvals<snr_threshold)
    mapvals[pts] = np.nan
    plt.pcolor(posLong,posLat,mapvals,cmap=cmap)
    plt.colorbar(label="Uncalibrated Flux (EPS)")
    #
    ra,dec=getRing(0.0,0.0,radius=0.5)
    plt.plot(ra,dec,color='k',linestyle=loosely_dashed,alpha=tl)
    plt.plot(ra,dec,color='w',linestyle=loosely_dashed_offset,alpha=tl)
    ra,dec=getRing(0.0,0.0,radius=1.00)
    plt.plot(ra,dec,color='k',linestyle=loosely_dashed,alpha=tl)
    plt.plot(ra,dec,color='w',linestyle=loosely_dashed_offset,alpha=tl)
    
    plt.ylabel(ylab)
    #
    plt.xlim(1.1,-1.1) # reverse axis for West to the right
    plt.ylim(-1.1,1.1) # North up
    #    
    #    
    plt.subplot(2,2,2)
    #
    plt.pcolor(posLong,posLat,snrvals,cmap=cmap)
    plt.colorbar(label="SNR")
    #
    ra,dec=getRing(0.0,0.0,radius=0.5)
    plt.plot(ra,dec,color='k',linestyle=loosely_dashed,alpha=tl)
    plt.plot(ra,dec,color='w',linestyle=loosely_dashed_offset,alpha=tl)
    ra,dec=getRing(0.0,0.0,radius=1.00)
    plt.plot(ra,dec,color='k',linestyle=loosely_dashed,alpha=tl)
    plt.plot(ra,dec,color='w',linestyle=loosely_dashed_offset,alpha=tl)
    #
    plt.xlim(1.1,-1.1) # reverse axis for West to the right
    plt.ylim(-1.1,1.1) # North up
    #
    #    
    plt.subplot(2,2,3)
    #
    plt.pcolor(posLong,posLat,nobsvals,cmap=cmap)
    plt.colorbar(label="No. of AF observations")
    #
    ra,dec=getRing(0.0,0.0,radius=0.5)
    plt.plot(ra,dec,color='k',linestyle=loosely_dashed,alpha=tl)
    plt.plot(ra,dec,color='w',linestyle=loosely_dashed_offset,alpha=tl)
    ra,dec=getRing(0.0,0.0,radius=1.00)
    plt.plot(ra,dec,color='k',linestyle=loosely_dashed,alpha=tl)
    plt.plot(ra,dec,color='w',linestyle=loosely_dashed_offset,alpha=tl)
    
    plt.xlabel(xlab)
    plt.ylabel(ylab)
    #
    plt.xlim(1.1,-1.1) # reverse axis for West to the right
    plt.ylim(-1.1,1.1) # North up
    #
    plt.subplot(2,2,4)
    #
    plt.pcolor(posLong,posLat,maskvals,cmap=cmap)
    plt.colorbar(label="Segregation Mask")   
    #
    ra,dec=getRing(0.0,0.0,radius=0.5)
    plt.plot(ra,dec,color='k',linestyle=loosely_dashed,alpha=tl)
    plt.plot(ra,dec,color='w',linestyle=loosely_dashed_offset,alpha=tl)
    ra,dec=getRing(0.0,0.0,radius=1.00)
    plt.plot(ra,dec,color='k',linestyle=loosely_dashed,alpha=tl)
    plt.plot(ra,dec,color='w',linestyle=loosely_dashed_offset,alpha=tl)
    
    plt.xlabel(xlab)
    #
    plt.xlim(1.1,-1.1) # reverse axis for West to the right
    plt.ylim(-1.1,1.1) # North up
    #
    #
    plt.show()
    
def getRing(offset_ra,offset_dec,radius=0.2):
    """
    Generate the coordinates of a circular ring.

    Parameters
    ----------
    offset_ra : float
        RA offset in arcsec.
    offset_dec : float
        Dec offset in arcsec.
    radius : float, optional
        Ring radius in arcsec.

    Returns
    -------
    ra : ndarray
        RA coordinates of the ring.
    dec : ndarray
        Dec coordinates of the ring.
    """
    dtr=math.pi/180.0
    # get circle to overplot on detection
    ang=np.arange(0,365,5)
    ra=np.zeros(len(ang))
    dec=np.zeros(len(ang))
    for i in range(len(ang)):
        ra[i]=offset_ra+radius*math.cos(ang[i]*dtr)
        dec[i]=offset_dec+radius*math.sin(ang[i]*dtr)
    return ra,dec


def getResidualImagePositionOffsets(nside=102, pixelsize=0.03):
    """
    Compute the RA and Dec offsets of all pixels in a residual image.

    Parameters
    ----------
    nside : int, optional
        Number of pixels along each image dimension.
    pixelsize : float, optional
        Pixel size in arcsec.

    Returns
    -------
    pos_lat : ndarray
        Declination offsets (arcsec), flattened to 1D.
    pos_long : ndarray
        Right ascension offsets (arcsec), flattened to 1D.
    """
    pos_lat=np.zeros(nside*nside)
    pos_long=np.zeros(nside*nside)
    #
    index=0
    for i in range(nside):
        current_xpos=(-0.5*nside*pixelsize)+(pixelsize*i)+0.5*pixelsize;
        for j in range(nside):
            current_ypos=(-0.5*nside*pixelsize)+(pixelsize*j)+(0.5*pixelsize);
            #
            pos_long[index]=current_xpos
            pos_lat[index]=current_ypos
            index+=1
    return pos_lat, pos_long



def getFluxConcentationAndMaskFractions(mydata, snr_threshold=15.0, top_npix=96):
    """ Method to evaluate flux_concentration, mask fraction, and mask_significant_fraction
    """
    flux_concentration = 1.0
    above_threshold_blob_npix = 0
    #
    flux = mydata.get('flux')
    error = mydata.get('error')
    mask = mydata.get('mask')
    #
    nz_pts = np.where(error>0)
    image_npix = len(nz_pts[0])
    if(len(nz_pts[0])>0):
        nominal_snr = flux[nz_pts]/error[nz_pts]
        mask = mask[nz_pts]
        flux = flux[nz_pts]
        #
        above_threshold_pts=np.where(nominal_snr>snr_threshold)
        above_threshold_blob_pts = np.where((mask>0)&(nominal_snr>snr_threshold))
        above_threshold_blob_npix = len(above_threshold_blob_pts[0])
        #
        #  Mask fraction
        mask_fraction = above_threshold_blob_npix/image_npix
        # Mask significant fraction
        mask_significant_fraction = above_threshold_blob_npix*1.0/len(above_threshold_pts[0])
        #
        if(above_threshold_blob_npix>top_npix):
            blob_values = flux[above_threshold_blob_pts]  
            order = np.argsort(blob_values)
            rorder = order[::-1]
            #
            sorted_flux = blob_values[rorder]
            top_flux = np.sum(sorted_flux[0:top_npix])
            all_flux = np.sum(sorted_flux)
            #
            flux_concentration=top_flux/all_flux
    return flux_concentration, mask_fraction, mask_significant_fraction



def getBarFillFraction(mydata, snr_threshold=15.0, xwidth=0.05, bar_radius=1.1):
    """ Method to evaluate bar-fill-fraction
    """
    # 
    bar_fill_fraction = 0.0 
    #
    poslat = mydata.get('poslat')
    poslong = mydata.get('poslong')
    flux  = mydata.get('flux')
    error  = mydata.get('error')
    mask = mydata.get('mask')
    #
    ywidth = np.sqrt(bar_radius*bar_radius+xwidth*xwidth)
    ratio = np.pi/(xwidth*2)
    nbins = int(np.ceil(ratio))
    ang_step=np.pi/nbins
    #
    nz_pts = np.where(error>0)
    if(len(nz_pts[0])>0):
        uu = poslat[nz_pts]
        vv = poslong[nz_pts]
        blob = mask[nz_pts]
        nominal_snr = flux[nz_pts]/error[nz_pts]
        #
        above_threshold_profile=np.zeros(nbins)
        for i in range(nbins):
            theta = i*ang_step
            xx = uu*np.cos(theta)-vv*np.sin(theta)
            yy = uu*np.sin(theta)+vv*np.cos(theta)
            #
            pts = np.where((abs(xx)<xwidth)&(abs(yy)<ywidth))
            if(len(pts[0])>0):                
                agh = np.where((blob[pts]>0)&(nominal_snr[pts]>snr_threshold))
                if(len(agh[0])>0):
                    above_threshold_profile[i] = len(agh[0])*1.0/len(pts[0]) 
                #
        #
        bar_fill_fraction = np.max(above_threshold_profile)
    #
    return bar_fill_fraction


def getRadialProfile(mydata,snr_threshold=15.0, 
                     step=0.05, start_radius=0.1, stop_radius=1.1,
                     fraction_limit=0.2):
    """
    Method to evaluate max_flux_radial_dist and max_flux_radial_dist_ratio
    """
    #
    maximum_radial_dist_above_limit = 0.0
    maximum_flux_radial_dist = 0.0
    #
    rbins = np.arange(start_radius,stop_radius+step,step)
    #
    poslat = mydata.get('poslat')
    poslong = mydata.get('poslong')
    flux  = mydata.get('flux')
    error  = mydata.get('error')
    #
    nz_pts = np.where(error>0)
    if(len(nz_pts[0])>0):
        radius = np.sqrt(poslat[nz_pts]*poslat[nz_pts]+poslong[nz_pts]*poslong[nz_pts])
        snr = flux[nz_pts]/error[nz_pts]
        nz_flux = flux[nz_pts]
        #
        profile=np.zeros(len(rbins)-1)
        rflux=np.zeros(len(rbins)-1)
        bincen=np.zeros(len(rbins)-1)
        #
        for i in range(len(rbins)-1):
            pts = np.where((radius>rbins[i])&(radius<=rbins[i+1]))
            if(len(pts[0])>0):
                agh = np.where(snr[pts]>snr_threshold)
                if(len(agh[0])>0):
                    profile[i] = len(agh[0])*1.0/len(pts[0]) 
                    idx = pts[0][agh[0]] # pts in radial bin SNR > snr threshold
                    rflux[i] = np.sum(nz_flux[idx])
                    bincen[i] = (rbins[i]+rbins[i+1])*0.5
        #
        mp = np.argmax(rflux)
        if rflux[mp] > 0:    
            maximum_flux_radial_dist = bincen[mp]
            max_flux_corresponding_ratio = profile[mp]
    #
    return maximum_flux_radial_dist, max_flux_corresponding_ratio

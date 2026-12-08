#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Created on Th Nov 21 2024 JT 
"""
import datetime
import warnings

import numpy as np
import astropy.units as u
from astropy import coordinates as coord
from synphot.models import Empirical1D

from syotools.models.base import PersistentModel
from syotools.spectra.spec_defaults import syn_spectra_library 
import synphot as syn
import stsynphot as stsyn

class Source(PersistentModel):
    def __init__(self):
        """
        Initialize a Source object. 

        Parameters:
        - name (str): The name of the source.
        - magnitude (float): The magnitude of the source.
        - redshift (float): The redshift value of the source.
        - extinction (float): The extinction value of the source.

        By default, this object is initialized with a synphot 
        flat spectrum in AB mag, normalized to ABmag = 30.  

        usage: 
            > from syotools.models.source import Source
            > s = Source()
            > s.set_sed('Flat (AB)', 25., 0., 0.0, 'galex,fuv')   
            or 
            > s.set_sed('QSO', 25., 0.0, 0.0, 'galex,fuv')   

            s.sed can also be manipulated with synphot syntax like so: 
            > s.sed.renorm(20., 'abmag', S.ObsBandpass('johnson,v'))
        """
        self.name = 'Flat (AB)'
        self.magnitude = 30. 
        self.redshift = 0. 
        self.extinction = 0.  
        self.renorm_band = 'johnson,v'
        self._ra = 135.0 * u.deg
        self._dec = 20.0 * u.deg
        self._date = datetime.date(2027, 3, 20)

        #set default here
        self.sed = None # Will be set in set_sed, do this so sed is in __init__.
        self.set_sed(self.name, self.magnitude, self.redshift, self.extinction)
        self.radius = 0 # point source

        # yes this is weird, required because the superclass expects
        # attributes to be present and initialized.
        super().__init__()

    @property
    def ra(self):
        return self._ra

    @ra.setter
    def ra(self, new_ra):
        if isinstance(new_ra, str):
            self._ra = coord.Angle(new_ra)
        elif isinstance(new_ra, (int, float)):
            self._ra = coord.Angle(new_ra * u.deg)
        elif isinstance(new_ra, u.Quantity):
            self._ra = coord.Angle(new_ra)
        else:
            raise ValueError(f"Unrecognized RA angle {new_ra}")

    @property
    def dec(self):
        return self._dec

    @dec.setter
    def dec(self, new_dec):
        if isinstance(new_dec, str):
            self._dec = coord.Angle(new_dec)
        elif isinstance(new_dec, (int, float)):
            self._dec = coord.Angle(new_dec * u.deg)
        elif isinstance(new_dec, u.Quantity):
            self._dec = coord.Angle(new_dec)
        else:
            raise ValueError(f"Unrecognized DEC angle {new_dec}")

    @property
    def date(self):
        return self._date

    @date.setter
    def date(self, new_date):
        if isinstance(new_date, datetime.date):
            self._date = new_date
        elif isinstance(new_date, datetime.datetime):
            self._date = new_date.date()
        elif isinstance(new_date, str):
            self._date = datetime.date.fromisoformat(new_date)
        else:
            raise ValueError(f"Could not parse date {new_date}")



    @property
    def coords(self):
        return coord.SkyCoord(ra=self.ra, dec=self.dec, frame="icrs")

    @coords.setter
    def coords(self):
        pass

    @property
    def coordinates(self):
        return self.coords

    @coordinates.setter
    def coordinates(self):
        pass

    def set_sed(self, source_name, magnitude, redshift, extinction, **kwargs):
        # parse the keyword arguments
        if "bandpass" in kwargs:
            bandpass = kwargs["bandpass"]
            del kwargs["bandpass"]
        else:
            bandpass = None

        if "radius" in kwargs:
            warnings.warn("Deprecated radius argument, use a geometry dictionary instead.")
            del kwargs["radius"]

        if "ra" in kwargs:
            ra = kwargs["ra"]
            if "dec" not in kwargs:
                warnings.warn("Set ra without dec")
            if "date" not in kwargs:
                warnings.warn("Set ra without date")
        else:
            ra=135.0
        if "dec" in kwargs:
            dec = kwargs["dec"]
            if "ra" not in kwargs:
                warnings.warn("Set dec without ra")
            if "date" not in kwargs:
                warnings.warn("Set dec without date")
        else:
            dec=20.0

        if "date" in kwargs:
            date = kwargs["date"]
            if "ra" not in kwargs:
                warnings.warn("Set date without ra")
            if "dec" not in kwargs:
                warnings.warn("Set date without dec")
        else:
            date="2027-03-20"

        if "ra" in kwargs: # had to keep them around to check on each other
            del kwargs["ra"]
        if "dec" in kwargs:
            del kwargs["dec"]
        if "date" in kwargs:
            del kwargs["date"]

        if "geometry" in kwargs:
            geometry = kwargs["geometry"]
            del kwargs["geometry"]
        else:
            geometry={"shape": "point"}

        if "library" in kwargs:
            library = kwargs["library"]
            del kwargs["library"]
        else:
            library=syn_spectra_library

        if "renorm" in kwargs:
            renorm = bool(kwargs["renorm"])
            del kwargs["renorm"]
        else:
            renorm = True
        

        self.name = source_name  
        self.sed = library[source_name]
        self.magnitude = magnitude
        self.redshift = redshift
        self.extinction = extinction
        # if the bandpass is none/unspecified, load the library default
        if bandpass is None:
            self.renorm_band = library[source_name].band
        else:
            self.renorm_band = bandpass

        self.ra = ra
        self.dec = dec
        self.date = date
        # one of "point", "flat", "gaussian2d", "sersic", "sersic_scale", "power"
        self.geometry = geometry
        #{"shape": "point", "major": 0.2 * u.arcsec, "minor": 0.1 * u.arcsec,
        #                "norm_method": "integ_infinity", "sersic_index": 2, "angle": 30*u.deg, "surf_area_units": "arcsec^2"}
        # shape is one of "point" or "gaussian2d" or "flat"
        # norm_method is one of "surf_center", "surf_scale", "integ_infinity"
        # surf_area_units is one of "arcsec^2" or "sr"

        new_sed = library[source_name]

        # now apply the other quantities via synphot 
        sp_redshift = syn.spectrum.SourceSpectrum(Empirical1D, points=new_sed.waveset * (1 + self.redshift), lookup_table=new_sed(new_sed.waveset))
        sp_ext = sp_redshift * syn.reddening.ReddeningLaw.from_extinction_model('mwavg').extinction_curve(self.extinction)

        if renorm:
            sp_norm = sp_ext.normalize(self.magnitude * u.ABmag, stsyn.spectrum.band(self.renorm_band), **kwargs)
        else:
            sp_norm = sp_ext

        self.sed = sp_norm

    def list_templates(self): 
        print(syn_spectra_library.keys()) 

    def __repr__(self):
        """
        Provide a string representation of the Source object.
        """
        return (f"Source(name={self.name!r}, magnitude={self.magnitude}, "
                f"redshift={self.redshift}, extinction={self.extinction}, "
                f"renorm band={self.renorm_band}) ")

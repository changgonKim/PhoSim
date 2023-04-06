See https://bitbucket.org/phosim/phosim_release/wiki/Home for documentation.

# README for archiving the MESSIER configuration for PhoSim

## Getting Started

First move the file under /data, /examples, and /commands for the configuration of the MESSIER telescope.

### Location of the essential files:

/data/CK_messier_XYpol_3mirror_v0.5_6thorder
/examples/star_CK
/command/CK_messier_3mirror_6thorder

### Running simulation

The command to run the MESSIER:

This runs the simulation and the result comes out on the ds9 directly.

```
$ ./phosim examples/star_CK -c command/CK_messier_3mirror_6thorder -i CK_messier_XYpol_3mirror_v0.5_6thorder --ds9
```

To change the exposure time, edit the exptime on the star_CK file.

## License

This project is licensed under the MIT License - see the [LICENSE.md](LICENSE.md) file for details

## Acknowledgments

* Hat tip to anyone whose code was used
* Inspiration
* etc

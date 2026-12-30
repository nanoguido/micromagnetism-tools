<p align="center"><img src="assets/magtools/mag-tools_azul.svg" alt="mag-tools" width="520"></p>

# micromagnetism-tools

Herramientas, entradas y notas del proyecto de skyrmions en nanotubos curvos con el
fork de mumax3 [nanoguido/3](https://github.com/nanoguido/3). El código de mumax3 vive en
ese fork; aquí está lo que lo rodea:

| Carpeta | Contenido |
| --- | --- |
| `env.sh`, `build.sh`, `submit.sh` | Entorno, compilación con procedencia y envío de corridas (se copian a `~/micromagnetism`, `mumax3/` y `run/`) |
| `tools/` | `profile.py`, `skyrmion_info.py`, `skyrmion_plot.py`, paquete `mmfmr` (FMR) |
| `inputs/` | Scripts `.mx3`, plantillas y lanzadores por proyecto (se copian a `~/micromagnetism/run/inputs/`) |
| `notes/` | Ideas, modelo analítico, figuras y el tutorial en PDF |

# ~/micromagnetism — mumax3 (fork nanoguido/3) en iffslurm

Todo lo necesario para compilar y correr está dentro de esta carpeta. Cada resultado
se puede rastrear hasta el binario exacto y el commit que lo produjo.

```
micromagnetism/
├── env.sh                 entorno único (Go, CUDA 12.9, CUDA_CC=75, CC=gcc)
├── tools/
│   ├── profile.py         genera perfiles R(z) (gaussian, tanh, expr) con encabezado de procedencia
│   └── skyrmion_info.py   posición, tamaño y forma del skyrmion desde mn = m·n
├── toolchain/go           Go 1.22
├── toolchain/gopath       caché de módulos Go
├── mumax3/
│   ├── src/               clon de github.com/nanoguido/3 (upstream = mumax/3)
│   ├── build.sh           compila src -> builds/<tag>/ (inmutable) y mueve "current"
│   ├── builds/<fecha>_<rama>_<commit>[-dirty]_cuda12.9_cc75/
│   │   ├── bin/mumax3     (solo lectura)
│   │   ├── BUILDINFO      commit, rama, versiones, sha256 del binario
│   │   ├── uncommitted.diff   (solo si se compiló con --allow-dirty)
│   │   └── logs/
│   └── current -> builds/...
└── run/
    ├── submit.sh          prepara la carpeta de corrida y lanza sbatch
    ├── inputs/            scripts .mx3 fuente; inputs/<proyecto>/ con plantillas y lanzadores
    └── <fecha>_<etiqueta>_<commit>/
        ├── input.mx3      copia congelada del script
        ├── job.slurm
        ├── PROVENANCE     build + sha256, jobid, nodo, GPU, tiempos
        └── input.out/     salida de mumax3
```

## Flujo

```bash
source ~/micromagnetism/env.sh
cd ~/micromagnetism/mumax3/src && git pull          # o trabajar en una rama
~/micromagnetism/mumax3/build.sh                      # exige árbol limpio
~/micromagnetism/run/submit.sh run/inputs/test.mx3 prueba --time 00:30:00
```

## Reglas

- Los builds nunca se sobrescriben; cada uno lleva fecha y commit en el nombre.
- `submit.sh` resuelve `current` al build concreto en el momento de enviar la corrida.
- Los kernels CUDA vienen precompilados (PTX) en los `*_wrapper.go` del repo. Si se
  agrega o modifica un `.cu`, regenerar con `cd src/cuda && make` y commitear los wrappers.

## Extensiones del fork (rama normal-anisotropy)

```
SetGeom(ext_ProfileTube("perfil.txt", 10e-9))   // tubo con radio R(z) desde archivo
ext_NormalFromProfile("perfil.txt")            // normal analítica (cosφ, sinφ, -R'(z))
ext_NormalFromGeom(3e-9)                       // o normal estimada desde la geometría
ext_AnisUAlongNormal = true                    // eje uniaxial = normal local
m = ext_NormalConfig()                         // m a lo largo de la normal
Save(ext_normal)
```

## Uso del cluster

- Como máximo 6 trabajos nuestros corriendo a la vez. `submit.sh` reparte cada trabajo en un carril
  `mx3_lane1..6` con `--dependency=singleton` (cambiar con `MM_LANES=n`). La etiqueta de la corrida
  queda en el campo Comment: `squeue -u $USER -o "%i %j %T %k %r"`.
- 12 CPUs por trabajo (48 CPUs / 4 GPUs por nodo) y `--mem=16G`; cada trabajo toma una GPU libre
  con un candado en /tmp del nodo.

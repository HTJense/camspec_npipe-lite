# Camspec-NPIPE-lite

See our paper [on arxiv](https://arxiv.org/abs/2510.09430).

# Installation

Step 1. Clone the repository:

```
  git clone https://github.com/HTJense/camspec_npipe-lite.git
```

Step 2. Install the likelihood:

```
  cd camspec_npipe-lite/
  pip install .
```

Step 3. Install the data:

```
  cobaya-install camspec_npipe_lite
```

# Usage

The likelihood is called `camspec_npipe_lite`. The default parameters are found in `camspec_npipe_lite.yaml`, and should be fine as-is. You can simply add the line to your likelihood block without any additional settings.

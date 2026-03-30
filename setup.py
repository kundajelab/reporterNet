from setuptools import setup, find_packages

setup(
    name="reporterNet",
    version="0.1",
    packages=find_packages(),
    install_requires=[
        "numpy==1.23.5",
        "tqdm",
        "pyfaidx==0.9.0.3",
    ],
    extras_require={
        'train': [
            'scikit-learn==1.3.2',
            "h5py==3.11.0",
            "pandas==2.0.3",
            "tensorflow==2.8.0",
            "keras==2.8.0",
            "protobuf==3.20.3",
            "matplotlib==3.7.4",
            "pyBigWig==0.3.22",
            "deepdish==0.3.7",
            "kundajelab-shap==1",
            "hdf5plugin==5.1.0",
            "modisco-lite==2.3.2",
            "deeplift==0.6.13.0"
        ],
    },
    entry_points={
        'console_scripts': [
            'reporterNet-train=reporterNet.train.training:train',
            'reporterNet-eval=reporterNet.evaluation.predict_and_evaluate:predict',
            'reporterNet-interpret=reporterNet.evaluation.interpretation:interpretation',
        ],
    },
)
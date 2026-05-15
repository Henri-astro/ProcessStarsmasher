Hi Future-Henri,

I know you will run into this problem again. And then you will do everything BUT read this readme file first!!! If you are having trouble running cuda:

You want to run this in a virtual environment (python -m venv gpuenv && gpuenv/bin/activate).
You want to install the required packages there:
pip install numpy
pip install pycuda --no-cache-dir

Yes, the "--no-cache-dir" is important.

Hope this helps.

Past-Henri

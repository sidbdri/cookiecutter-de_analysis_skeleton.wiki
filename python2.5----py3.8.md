- [Here](https://medium.com/analytics-vidhya/how-to-install-and-switch-between-different-python-versions-in-ubuntu-16-04-dc1726796b9b) some instruction of installing/switching py2->py3


- [Here](https://www.python.org/dev/peps/pep-0394/#recommendation) it states that the OLD recommendation was to keep python command pointing to py2 

> The python command should always invoke Python 2 (to prevent hard-to-diagnose errors when Python 2 code is run on Python 3).

but it also states that it is recommended to use VE to control the py env, which is what we are doing right now.


- A post from [here](https://askubuntu.com/questions/1188057/how-to-switch-python-2-7-to-python-3-7-in-ubuntu-19-10) suggested:
> python will and also should refer to Python 2 - this was decided in order to not brake compatibility. Do not try to change this, or you could break parts of your system
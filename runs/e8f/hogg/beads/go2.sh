P=../venv/bin/python
sleep 1
(for n in 4 1 8 2 6 10; do taskset -c 2 $P steps.py 300 lone 1 $n 200 3 >> steps1.log 2>>err.log; done) &
(for n in 4 1 8 2 6 10; do taskset -c 3 $P steps.py 350 lone 1 $n 200 4 >> steps1.log 2>>err.log; done) &
wait

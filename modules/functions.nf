// Java heap for GATK: ~80% of the task memory, at least 1 GB
def jmem(task) { Math.max(1, (task.memory.toGiga() * 0.8) as int) }

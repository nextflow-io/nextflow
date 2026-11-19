nextflow.enable.types = true

params
{
    x: Integer = 1
}

def f(a)
{
    if (a)
    {
        g()
    }
    else
    {
        try
        {
            h()
        }
        catch (e)
        {
        }
    }
}

process P
{
    script:
    'echo'
}

workflow
{
    f(params.x)
}

output
{
}
